// Written for solidcorex. Apache-2.0.
// Ported from solidcore `.../eval/forms_view_queries/native_face.rs` (`PreparedFace`'s
// queries, the visibility search and its helpers; pin ba1011fe0d, #26471). Changes: see the
// parent module; the callbacks take a `Budget` and answer `Result<bool>`, a cancellation being
// `FormsError::Cancelled`; the nominal splits are `scx_nurbs::bezier::split` (the pin's
// `query::split_at`).
//! Region and visibility proofs over a [`PreparedFace`]: whether a screen region takes the
//! face (window, crossing or lasso), and whether a visible material point lies inside it.

use scx_num::budget::Budget;
use scx_num::eft::two_sum;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::bezier::split;

use super::bernstein::{parity_through, split_native_tensor, value_in_place};
use super::screen::{
    self, RegionBoundary, project_bounds, region_contains_box, visibility_outside,
};
use super::{
    Control, FormsError, Homogeneous, MAX_CONTROLS, MAX_DEGREE, MAX_DEPTH, PreparedFace, Result,
    Tile, bad, disjoint, enclosed_control, enclosure, ivl, spend, valid_controls, zip,
};
use crate::view_queries::Projection;

/// The screen size under which a tile near the selection boundary is not split further.
const SCREEN_UNCERTAINTY: f64 = 0.25;

/// The most work of the probes at a root tile's corners (the pin's 16,384).
const CORNER_WORK: u64 = 16_384;

const UNRESOLVED: &str =
    "Form face visibility remains unresolved; move the selection boundary or view slightly";

/// `[lo, hi]`.
const fn pair(x: Ivl) -> [f64; 2] {
    [x.lo, x.hi]
}

/// The middle, without overflow for finite ends (the pin's `Interval::midpoint`).
fn midpoint(x: Ivl) -> f64 {
    x.lo * 0.5 + x.hi * 0.5
}

/// The Cartesian point of a homogeneous one, where its weight divides.
fn project(h: Homogeneous) -> Option<Point3> {
    let p = Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    (h[3].abs() > f64::MIN_POSITIVE && p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
        .then_some(p)
}

fn cancelled(error: &FormsError) -> bool {
    matches!(error, FormsError::Cancelled)
}

impl Tile {
    /// Every control's enclosure.
    fn bounded_controls(&self) -> impl ExactSizeIterator<Item = Control> + '_ {
        self.controls.iter().enumerate().map(|(i, point)| {
            self.enclosed
                .as_ref()
                .and_then(|bounds| bounds.get(i))
                .copied()
                .unwrap_or_else(|| enclosed_control(point))
        })
    }

    /// The controls' homogeneous enclosures as `[lo, hi]` pairs: correlated coordinates, so
    /// a tilted tile's depth and footprint proofs do not see a world box's far corners.
    fn occlusion_controls(&self, budget: &mut Budget) -> Result<Vec<[[f64; 2]; 4]>> {
        spend(budget, self.controls.len())?;
        Ok(self.bounded_controls().map(|h| h.map(pair)).collect())
    }
}

/// What one visit of a tile proved.
enum Node {
    Visible,
    Hidden,
    Split,
}

/// What one deepening pass under a tile found.
enum Pass {
    Visible,
    Hidden,
    Cutoff(Option<FormsError>),
}

#[derive(Clone, Copy)]
struct Visit {
    root: usize,
    /// The binary heap address: 1 is the root, `2 n` and `2 n + 1` its children.
    path: u32,
    depth: usize,
    limit: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Proof {
    Hidden,
    Split,
}

#[derive(Clone, Copy)]
struct Memo {
    root: usize,
    path: u32,
    depth: usize,
    proof: Proof,
}

/// The query-local proof cache: at most [`Search::SLOTS`] entries in pages made as needed.
/// A collision evicts a memo only, never geometry or a pending obligation.
struct Search<'a> {
    budget: &'a mut Budget,
    pages: Vec<Option<Vec<Memo>>>,
}

impl Search<'_> {
    const SLOTS: usize = 4096;
    const PAGE: usize = 64;

    fn slot(visit: Visit) -> usize {
        let mut hash =
            (visit.path as usize).wrapping_mul(0x9e37_79b1) ^ visit.root.wrapping_mul(0x85eb_ca6b);
        hash ^= hash >> 16;
        hash = hash.wrapping_mul(0xc2b2_ae35);
        (hash ^ (hash >> 13) ^ visit.depth.rotate_left(5)) & (Self::SLOTS - 1)
    }

    fn get(&mut self, visit: Visit) -> Result<Option<Proof>> {
        spend(self.budget, 1)?;
        let slot = Self::slot(visit);
        let entry = self
            .pages
            .get(slot / Self::PAGE)
            .and_then(Option::as_ref)
            .and_then(|page| page.get(slot % Self::PAGE));
        Ok(entry
            .filter(|e| e.root == visit.root && e.path == visit.path && e.depth == visit.depth)
            .map(|e| e.proof))
    }

    fn remember(&mut self, visit: Visit, proof: Proof) -> Result<()> {
        let slot = Self::slot(visit);
        let directory = if self.pages.is_empty() {
            Self::SLOTS / Self::PAGE
        } else {
            0
        };
        let page_missing = self
            .pages
            .get(slot / Self::PAGE)
            .and_then(Option::as_ref)
            .is_none();
        let page = if page_missing { Self::PAGE } else { 0 };
        // A memo is optional: charge only a write that can run to completion.
        if self.budget.remaining() < (1 + directory + page) as u64 {
            return Ok(());
        }
        spend(self.budget, 1)?;
        if self.pages.is_empty() {
            let count = Self::SLOTS / Self::PAGE;
            spend(self.budget, count)?;
            self.pages.resize_with(count, || None);
        }
        let entries = self
            .pages
            .get_mut(slot / Self::PAGE)
            .ok_or_else(|| bad("native Form visibility memo page is missing"))?;
        if entries.is_none() {
            spend(self.budget, Self::PAGE)?;
            *entries = Some(vec![
                Memo {
                    root: 0,
                    path: 0,
                    depth: 0,
                    proof: Proof::Hidden,
                };
                Self::PAGE
            ]);
        }
        let entry = entries
            .as_mut()
            .and_then(|page| page.get_mut(slot % Self::PAGE))
            .ok_or_else(|| bad("native Form visibility memo entry is missing"))?;
        *entry = Memo {
            root: visit.root,
            path: visit.path,
            depth: visit.depth,
            proof,
        };
        Ok(())
    }
}

/// `uv` at the tile's `local` fractions.
fn at_local(tile: &Tile, local: [f64; 2]) -> [f64; 2] {
    [
        tile.uv[0][0] * (1.0 - local[0]) + tile.uv[0][1] * local[0],
        tile.uv[1][0] * (1.0 - local[1]) + tile.uv[1][1] * local[1],
    ]
}

impl PreparedFace {
    /// Whether the screen `region` takes the face. A crossing selection needs any material
    /// point inside it; a window or lasso the whole trimmed image. Subdivision in uv covers
    /// interior silhouettes and folds as well as the boundary. Occlusion is
    /// [`PreparedFace::group_has_visible`]'s.
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for a malformed region, a face that crosses the near plane,
    /// a selection boundary through a vertex's uncertainty band or too close to the face to
    /// decide; [`FormsError::Exhausted`] when the budget runs out.
    pub fn takes(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        budget: &mut Budget,
    ) -> Result<bool> {
        screen::validate(region, budget)?;
        self.qualify_join_bands(proj, region, budget)?;
        let mut front = 0;
        // A window holding every tile's whole projected hull holds all the material; a
        // crossing still needs a witness, and a lasso may be concave.
        let mut window_contains_all = !region.crossing() && region.vertices().len() == 0;
        for tile in &self.tiles {
            spend(budget, tile.controls.len())?;
            if let Some(bounds) = project_tile(proj, tile)? {
                front += 1;
                if window_contains_all {
                    spend(budget, 1)?;
                    window_contains_all = region_contains_box(region, bounds);
                }
            }
        }
        if front == 0 {
            return Ok(false);
        }
        if front != self.tiles.len() {
            return Err(bad(
                "the Form face crosses the camera near plane; rotate or zoom out",
            ));
        }
        if window_contains_all {
            return Ok(true);
        }
        let crossing = region.crossing() && region.vertices().len() == 0;
        let mut uncertain = None;
        for tile in &self.tiles {
            match self.classify(proj, region, tile, budget, 0) {
                Ok(value) if value == crossing => return Ok(value),
                Ok(_) => {}
                Err(error) => uncertain = Some(error),
            }
        }
        uncertain.map_or(Ok(!crossing), Err)
    }

    /// Whether an exact material point inside `region` passes the display's `visible` test:
    /// [`PreparedFace::group_has_visible`] over this face alone.
    ///
    /// # Errors
    ///
    /// As [`PreparedFace::group_has_visible`].
    pub fn has_visible<V, O>(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        budget: &mut Budget,
        visible: &mut V,
        occluded_hull: &mut O,
    ) -> Result<bool>
    where
        V: FnMut(Point3, &mut Budget) -> Result<bool>,
        O: FnMut(&[[[f64; 2]; 4]], &mut Budget) -> Result<bool>,
    {
        Self::group_has_visible(
            core::slice::from_ref(self),
            proj,
            region,
            budget,
            visible,
            occluded_hull,
        )
    }

    /// Whether any of `faces` has an exact material point inside `region` that `visible`
    /// accepts; hidden witnesses alone never prove a face hidden, `occluded_hull` (a tile's
    /// enclosed controls) does.
    ///
    /// Iterative deepening takes every root tile to the same depth before going deeper, so a
    /// wide unresolved silhouette cannot hide a later visible witness. A pass keeps one
    /// depth-first branch and its siblings (at most `2 (MAX_DEPTH + 1)` tiles); a bounded
    /// proof cache spares re-proving known subtrees, and every pass, cache access and
    /// reconstruction is charged.
    ///
    /// # Errors
    ///
    /// [`FormsError::Cancelled`] as soon as a callback answers it; [`FormsError::Invalid`]
    /// for a malformed region, no faces, or a search left unresolved at [`MAX_DEPTH`], and
    /// otherwise the last uncertainty; [`FormsError::Exhausted`] when the budget runs out.
    pub fn group_has_visible<V, O>(
        faces: &[Self],
        proj: &Projection,
        region: &impl RegionBoundary,
        budget: &mut Budget,
        visible: &mut V,
        occluded_hull: &mut O,
    ) -> Result<bool>
    where
        V: FnMut(Point3, &mut Budget) -> Result<bool>,
        O: FnMut(&[[[f64; 2]; 4]], &mut Budget) -> Result<bool>,
    {
        screen::validate(region, budget)?;
        if faces.is_empty() {
            return Err(bad("no prepared native Form pieces for visibility"));
        }
        let mut search = Search {
            budget,
            pages: Vec::new(),
        };
        for limit in 0..=MAX_DEPTH {
            let mut cutoff = false;
            let mut uncertain = None;
            let mut root = 0usize;
            for face in faces {
                let first_root = root;
                root = root
                    .checked_add(face.tiles.len())
                    .ok_or_else(|| bad("native Form root ordinal overflowed"))?;
                spend(search.budget, 1)?;
                if face.tiles.is_empty() || face.tiles.len() > MAX_CONTROLS {
                    uncertain = Some(bad("invalid prepared Form visibility tile count"));
                    continue;
                }
                if let Err(error) = face.qualify_join_bands(proj, region, search.budget) {
                    uncertain = Some(error);
                    continue;
                }
                for (index, tile) in face.tiles.iter().enumerate() {
                    let visit = Visit {
                        root: first_root + index,
                        path: 1,
                        depth: 0,
                        limit,
                    };
                    match face.visible_through(
                        proj,
                        region,
                        tile,
                        &mut search,
                        visible,
                        occluded_hull,
                        visit,
                    ) {
                        Ok(Pass::Visible) => return Ok(true),
                        Ok(Pass::Hidden) => {}
                        Ok(Pass::Cutoff(error)) => {
                            cutoff = true;
                            if error.is_some() {
                                uncertain = error;
                            }
                        }
                        Err(error) if cancelled(&error) => return Err(error),
                        Err(error) => uncertain = Some(error),
                    }
                }
            }
            if !cutoff {
                return uncertain.map_or(Ok(false), Err);
            }
        }
        Err(bad(UNRESOLVED))
    }

    #[allow(clippy::too_many_arguments)] // the pin's search state, threaded through
    fn visible_through<V, O>(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        tile: &Tile,
        search: &mut Search<'_>,
        visible: &mut V,
        occluded_hull: &mut O,
        visit: Visit,
    ) -> Result<Pass>
    where
        V: FnMut(Point3, &mut Budget) -> Result<bool>,
        O: FnMut(&[[[f64; 2]; 4]], &mut Budget) -> Result<bool>,
    {
        let node = match search.get(visit)? {
            Some(Proof::Hidden) => return Ok(Pass::Hidden),
            Some(Proof::Split) => {
                let work = tile
                    .controls
                    .len()
                    .checked_mul(tile.degree[0] + tile.degree[1] + 2)
                    .ok_or_else(|| bad("native Form reconstruction work overflowed"))?;
                spend(search.budget, work)?;
                Node::Split
            }
            None => self.visible_tile(
                proj,
                region,
                tile,
                search.budget,
                visible,
                occluded_hull,
                visit,
            )?,
        };
        match node {
            Node::Visible => Ok(Pass::Visible),
            Node::Hidden => {
                search.remember(visit, Proof::Hidden)?;
                Ok(Pass::Hidden)
            }
            Node::Split => {
                search.remember(visit, Proof::Split)?;
                if visit.depth == visit.limit {
                    return Ok(Pass::Cutoff(None));
                }
                spend(search.budget, 2)?;
                let children = split_tile(tile, visit.depth % 2, search.budget)?;
                let mut cutoff = false;
                let mut uncertain = None;
                for (index, child) in (0u32..).zip(&children) {
                    let path = visit
                        .path
                        .checked_mul(2)
                        .and_then(|path| path.checked_add(index))
                        .ok_or_else(|| bad("native Form subdivision path overflowed"))?;
                    let child_visit = Visit {
                        path,
                        depth: visit.depth + 1,
                        ..visit
                    };
                    match self.visible_through(
                        proj,
                        region,
                        child,
                        search,
                        visible,
                        occluded_hull,
                        child_visit,
                    ) {
                        Ok(Pass::Visible) => return Ok(Pass::Visible),
                        Ok(Pass::Hidden) => {}
                        Ok(Pass::Cutoff(error)) => {
                            cutoff = true;
                            if error.is_some() {
                                uncertain = error;
                            }
                        }
                        Err(error) if cancelled(&error) => return Err(error),
                        Err(error) => uncertain = Some(error),
                    }
                }
                if cutoff {
                    Ok(Pass::Cutoff(uncertain))
                } else if let Some(error) = uncertain {
                    Err(error)
                } else {
                    search.remember(visit, Proof::Hidden)?;
                    Ok(Pass::Hidden)
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)] // the pin's search state, threaded through
    fn visible_tile<V, O>(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        tile: &Tile,
        budget: &mut Budget,
        visible: &mut V,
        occluded_hull: &mut O,
        visit: Visit,
    ) -> Result<Node>
    where
        V: FnMut(Point3, &mut Budget) -> Result<bool>,
        O: FnMut(&[[[f64; 2]; 4]], &mut Budget) -> Result<bool>,
    {
        let [p, q] = tile.degree;
        if p == 0
            || q == 0
            || p > MAX_DEGREE
            || q > MAX_DEGREE
            || tile.controls.len() != (p + 1) * (q + 1)
            || tile
                .uv
                .iter()
                .any(|range| !range[0].is_finite() || !range[1].is_finite() || range[0] >= range[1])
        {
            return Err(bad("invalid prepared Form visibility tile shape"));
        }
        // A split copies its parent's two outer corners, whose visibility the parent checked
        // before it published its split.
        let inherited_edge =
            (visit.depth > 0).then(|| ((visit.depth - 1) % 2, f64::from(visit.path & 1)));
        let witnesses = if inherited_edge.is_some() { 3 } else { 5 };
        // One tensor midpoint, one split, the controls' projection and up to five witness
        // checks; trims and rays charge their own work.
        let work = tile
            .controls
            .len()
            .checked_mul(3 * (p + q + 2) + 16)
            .and_then(|work| {
                work.checked_add(region.vertices().len() * (2 + 2 * witnesses) + 4 * witnesses + 12)
            })
            .ok_or_else(|| bad("Form visibility work size overflowed"))?;
        spend(budget, work)?;
        if !valid_controls(&tile.controls) {
            return Err(bad("invalid prepared Form visibility coefficients"));
        }
        let Some(bbox) = project_tile(proj, tile)? else {
            return Ok(Node::Hidden);
        };
        if visibility_outside(region, bbox) {
            return Ok(Node::Hidden);
        }
        let mut material = false;
        for (local, corner) in [
            ([0.0, 0.0], Some(0)),
            ([1.0, 0.0], Some(p)),
            ([0.0, 1.0], Some(q * (p + 1))),
            ([1.0, 1.0], Some(q * (p + 1) + p)),
            ([0.5, 0.5], None),
        ] {
            if inherited_edge.is_some_and(|(axis, side)| local.get(axis) == Some(&side)) {
                continue;
            }
            if self.inside(at_local(tile, local), budget)? != Some(true) {
                continue;
            }
            material = true;
            let (world, enclosed) = match corner {
                Some(index) => {
                    let point = *tile
                        .controls
                        .get(index)
                        .ok_or_else(|| bad("missing Form material corner"))?;
                    let enclosed = tile
                        .bounded_control(index)
                        .ok_or_else(|| bad("missing Form material corner"))?;
                    (point, enclosed)
                }
                None => (eval_tile(tile, local)?, enclosed_tile_value(tile, local)?),
            };
            if witness_visible(proj, region, world, enclosed, budget, visible)? {
                return Ok(Node::Visible);
            }
        }
        if (!material && self.empty_tile(tile, budget)?)
            || occluded_hull(&tile.occlusion_controls(budget)?, budget)?
        {
            return Ok(Node::Hidden);
        }
        if visit.limit == 0
            && self.tiles.len() == 1
            && self.root_corner_visible(proj, region, tile, budget, visible)?
        {
            return Ok(Node::Visible);
        }
        if visit.depth == MAX_DEPTH {
            return Err(bad(UNRESOLVED));
        }
        Ok(Node::Split)
    }

    /// A narrow strip at a trim corner can hold a visible point while the trim ends and the
    /// tile's middle are hidden: probe inward at several scales, on at most
    /// [`CORNER_WORK`] units, before whole deepening passes. A probe only ever supplies a
    /// verified visible witness. The pin gives the probes no more than a sixteenth of the
    /// budget; here a budget that ends in them ends the query.
    fn root_corner_visible<V>(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        tile: &Tile,
        budget: &mut Budget,
        visible: &mut V,
    ) -> Result<bool>
    where
        V: FnMut(Point3, &mut Budget) -> Result<bool>,
    {
        let mut work = budget.part(CORNER_WORK);
        let found = (|| {
            let tensor = tile.controls.len() * (tile.degree[0] + tile.degree[1] + 2);
            for exponent in (3..=19).step_by(2) {
                let t = scx_num::fmath::powi(0.5, exponent);
                for local in [[t, t], [1.0 - t, t], [t, 1.0 - t], [1.0 - t, 1.0 - t]] {
                    spend(&mut work, 16)?;
                    let uv = zip(tile.uv, local, |[lo, hi], t| lo * (1. - t) + hi * t);
                    if self.inside(uv, &mut work)? != Some(true) {
                        continue;
                    }
                    spend(&mut work, 2 * tensor + region.vertices().len() * 2 + 16)?;
                    if witness_visible(
                        proj,
                        region,
                        eval_tile(tile, local)?,
                        enclosed_tile_value(tile, local)?,
                        &mut work,
                        visible,
                    )? {
                        return Ok(true);
                    }
                }
            }
            Ok::<_, FormsError>(false)
        })();
        // perf: a probe that runs its allowance out is charged the whole allowance (the pin
        // charges the probes that fit); the work is the same either way.
        budget.charge(work.charged().min(CORNER_WORK))?;
        match found {
            Err(error) if cancelled(&error) => Err(error),
            Ok(found) => Ok(found),
            Err(_) => Ok(false),
        }
    }

    /// A report of why a visibility query failed, on its own fresh `budget`, so it cannot
    /// change the query's answer: the actual tensor and trim witnesses it found.
    pub fn visibility_diagnostic<V, O>(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        budget: u64,
        visible: &mut V,
        occluded_hull: &mut O,
    ) -> String
    where
        V: FnMut(Point3, &mut Budget) -> Result<bool>,
        O: FnMut(&[[[f64; 2]; 4]], &mut Budget) -> Result<bool>,
    {
        let mut account = Budget::new(budget);
        let mut details = Vec::new();
        let (mut roots, mut material, mut in_region, mut hidden, mut certified) = (0, 0, 0, 0, 0);
        let mut witness = None;
        let mut failure = None;
        'roots: for (index, tile) in self.tiles.iter().take(MAX_CONTROLS).enumerate() {
            let mut root_material = 0;
            let mut root_region = 0;
            for j in 0..=4u8 {
                for i in 0..=4u8 {
                    let local = [f64::from(i) / 4.0, f64::from(j) / 4.0];
                    let uv = zip(tile.uv, local, |[lo, hi], t| lo * (1. - t) + hi * t);
                    let probe = (|| -> Result<Option<bool>> {
                        spend(
                            &mut account,
                            2 * tile.controls.len() * (tile.degree[0] + tile.degree[1] + 2)
                                + region.vertices().len() * 2
                                + 4,
                        )?;
                        if self.inside(uv, &mut account)? != Some(true) {
                            return Ok(None);
                        }
                        root_material += 1;
                        material += 1;
                        let world = eval_tile(tile, local)?;
                        let screen = project_bounds(
                            proj,
                            core::iter::once(enclosed_tile_value(tile, local)?),
                        )?;
                        if !screen.is_some_and(|bounds| region_contains_box(region, bounds)) {
                            return Ok(None);
                        }
                        root_region += 1;
                        in_region += 1;
                        let point = project(world)
                            .ok_or_else(|| bad("invalid diagnostic tensor witness"))?;
                        visible(point, &mut account).map(Some)
                    })();
                    match probe {
                        Ok(Some(true)) => {
                            witness = Some(format!("root={index}, local={local:?}, raw_uv={uv:?}"));
                            break 'roots;
                        }
                        Ok(Some(false)) => hidden += 1,
                        Ok(None) => {}
                        Err(error) => {
                            failure = Some(error);
                            break 'roots;
                        }
                    }
                }
            }
            let certificate = tile
                .occlusion_controls(&mut account)
                .and_then(|h| occluded_hull(&h, &mut account));
            certified += usize::from(certificate == Ok(true));
            roots += 1;
            if index < 8 {
                details.push(format!(
                    "root={index}, raw_uv={:?}, material={root_material}, in_region={root_region}, hull={certificate:?}",
                    tile.uv
                ));
            }
            if let Err(error) = certificate {
                failure = Some(error);
                break;
            }
        }
        format!(
            "native={}, roots={roots}/{}, material={material}, in_region={in_region}, hidden_witnesses={hidden}, certified_roots={certified}, visible={witness:?}, failure={failure:?}, used={}: {}",
            self.native_face,
            self.tiles.len(),
            account.used().min(budget),
            details.join("; ")
        )
    }

    /// Whether `region` takes this tile's material: `true` for a crossing that touches it
    /// or a window that holds it.
    fn classify(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        tile: &Tile,
        budget: &mut Budget,
        depth: usize,
    ) -> Result<bool> {
        let [p, q] = tile.degree;
        let work = tile
            .controls
            .len()
            .checked_mul(p + q + 2)
            .and_then(|work| work.checked_add(region.vertices().len() * 12))
            .ok_or_else(|| bad("Form face work size overflowed"))?;
        spend(budget, work)?;
        let bounds = project_tile(proj, tile)?
            .ok_or_else(|| bad("Form face projection changed its near-plane coverage"))?;
        let rect = region.rect_bounds();
        let crossing = region.crossing() && region.vertices().len() == 0;
        if disjoint(bounds, rect) && (crossing || self.empty_tile(tile, budget)?) {
            return Ok(!crossing);
        }
        // Holding the whole untrimmed patch holds its material too.
        if !crossing && region_contains_box(region, bounds) {
            return Ok(true);
        }
        let midpoint = tile.uv.map(|range| range[0] * 0.5 + range[1] * 0.5);
        for local in [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [0.5, 0.5]] {
            if self.inside(at_local(tile, local), budget)? == Some(true) {
                let screen =
                    project_bounds(proj, core::iter::once(enclosed_tile_value(tile, local)?))?
                        .ok_or_else(|| bad("Form material witness is behind the camera"))?;
                if crossing && region_contains_box(region, screen) {
                    return Ok(true);
                }
                if !crossing && visibility_outside(region, screen) {
                    return Ok(false);
                }
            }
        }
        // With no trim in this uv rectangle, the middle's membership is the whole connected
        // rectangle's, a hole's included.
        if self.trim_clear(tile.uv, budget)? && self.inside(midpoint, budget)? == Some(false) {
            return Ok(!crossing);
        }
        if depth == MAX_DEPTH
            || (bounds[2] - bounds[0]).max(bounds[3] - bounds[1]) <= SCREEN_UNCERTAINTY
        {
            return Err(bad(
                "a Form face lies too close to the selection boundary; move the boundary slightly",
            ));
        }
        let children = split_tile(tile, depth % 2, budget)?;
        let [first, second] = &children;
        let left = self.classify(proj, region, first, budget, depth + 1);
        if left == Ok(crossing) {
            return left;
        }
        let right = self.classify(proj, region, second, budget, depth + 1);
        if right == Ok(crossing) {
            return right;
        }
        left.and(right)
    }

    /// Refuse a region whose boundary crosses a vertex's uncertainty band.
    fn qualify_join_bands(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        budget: &mut Budget,
    ) -> Result<()> {
        for join in &self.joins {
            spend(budget, 8 + region.vertices().len() * 4)?;
            let corners: Vec<Homogeneous> = join.world[0]
                .into_iter()
                .flat_map(|x| {
                    join.world[1]
                        .into_iter()
                        .flat_map(move |y| join.world[2].into_iter().map(move |z| [x, y, z, 1.0]))
                })
                .collect();
            let Some(box_) = project_bounds(proj, corners.iter().map(enclosed_control))? else {
                continue;
            };
            if !region_contains_box(region, box_) && !visibility_outside(region, box_) {
                return Err(bad(
                    "selection boundary crosses a native Form vertex's recorded trim uncertainty",
                ));
            }
        }
        Ok(())
    }

    /// Whether `point` of uv is inside the trimmed face; `None` inside a join band or where
    /// neither ray decides.
    fn inside(&self, point: [f64; 2], budget: &mut Budget) -> Result<Option<bool>> {
        if point.iter().any(|value| !value.is_finite()) {
            return Err(bad("invalid Form trim query point"));
        }
        spend(budget, self.joins.len())?;
        if self.joins.iter().any(|join| {
            point
                .into_iter()
                .zip(join.uv)
                .all(|(p, [lo, hi])| lo <= p && p <= hi)
        }) {
            return Ok(None);
        }
        let horizontal = self.trim_parity(point, 0, budget)?;
        if horizontal.is_some() || self.trim_bounds.is_empty() {
            return Ok(horizontal);
        }
        // A ray through the uncertain v of a shared knot can stay undecided far from the
        // boundary; the perpendicular ray measures the same winding on the same budget.
        self.trim_parity(point, 1, budget)
    }

    fn trim_parity(
        &self,
        point: [f64; 2],
        axis: usize,
        budget: &mut Budget,
    ) -> Result<Option<bool>> {
        let mut parity = false;
        for (i, curve) in self.trims.iter().enumerate() {
            let exact;
            let controls = if let Some(bounds) = self.trim_bounds.get(&i) {
                Some(bounds.as_slice())
            } else if axis != 0 {
                spend(budget, curve.len())?;
                exact = curve.iter().map(enclosed_control).collect::<Vec<_>>();
                Some(exact.as_slice())
            } else {
                None
            };
            let crosses = if let Some(bounds) = controls {
                parity_through(bounds, point.map(ivl::at), point, axis, MAX_DEPTH, budget)?
            } else {
                ray_crosses(curve, point, budget, 0)?
            };
            match crosses {
                Some(crosses) => parity ^= crosses,
                None => return Ok(None),
            }
        }
        Ok(Some(parity))
    }

    /// Whether no trim and no join band meets the closed uv rectangle.
    fn trim_clear(&self, uv: [[f64; 2]; 2], budget: &mut Budget) -> Result<bool> {
        spend(budget, self.joins.len())?;
        if self.joins.iter().any(|join| {
            uv.into_iter()
                .zip(join.uv)
                .all(|([lo, hi], [a, b])| lo <= b && a <= hi)
        }) {
            return Ok(false);
        }
        let rect = [uv[0][0], uv[1][0], uv[0][1], uv[1][1]];
        for (i, curve) in self.trims.iter().enumerate() {
            let clear = if let Some(bounds) = self.trim_bounds.get(&i) {
                enclosure::curve_clear(bounds, rect, budget, 0)?
            } else {
                curve_clear(curve, rect, budget, 0)?
            };
            if !clear {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn empty_tile(&self, tile: &Tile, budget: &mut Budget) -> Result<bool> {
        Ok(self.trim_clear(tile.uv, budget)?
            && self.inside(tile.uv.map(|range| range[0] * 0.5 + range[1] * 0.5), budget)?
                == Some(false))
    }

    /// Whether a linear isoparametric line of a tile certainly crosses a screen-line drag
    /// (a zero-width crossing rectangle) with the crossing's whole world enclosure visible
    /// to `visible_box`. An inconclusive candidate leaves the ordinary search to decide.
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for a malformed region or one crossing a join band;
    /// [`FormsError::Exhausted`] when the budget runs out; a callback's error.
    pub fn visible_line_crossing(
        &self,
        proj: &Projection,
        region: &impl RegionBoundary,
        budget: &mut Budget,
        visible_box: &mut impl FnMut([[f64; 2]; 3], &mut Budget) -> Result<bool>,
    ) -> Result<bool> {
        if !region.crossing() || region.vertices().next().is_some() {
            return Ok(false);
        }
        let rect = region.rect_bounds();
        let (vertical, coordinate, along) = match (rect[0] == rect[2], rect[1] == rect[3]) {
            (true, false) => (true, rect[0], [rect[1], rect[3]]),
            (false, true) => (false, rect[1], [rect[0], rect[2]]),
            _ => return Ok(false),
        };
        screen::validate(region, budget)?;
        self.qualify_join_bands(proj, region, budget)?;
        for tile in &self.tiles {
            let [du, dv] = tile.degree;
            for (along_u, degree, across) in [(true, du, dv), (false, dv, du)] {
                spend(budget, 1)?;
                if degree != 1 {
                    continue;
                }
                spend(budget, 8 * tile.controls.len() * (across + 2))?;
                let local = |t| if along_u { [t, 0.5] } else { [0.5, t] };
                let a = enclosed_tile_value(tile, local(0.0))?;
                let b = enclosed_tile_value(tile, local(1.0))?;
                let level = |h| screen::line_level(proj, vertical, coordinate, h);
                let (fa, fb) = (level(a), level(b));
                if !((fa.hi < 0. && fb.lo > 0.) || (fb.hi < 0. && fa.lo > 0.)) {
                    continue;
                }
                // The homogeneous numerator is affine in this parameter, for a rational
                // surface and a perspective camera too: opposite signs prove a zero and
                // enclose the only one at fa / (fa - fb).
                let Some(t) = ivl::intersect(fa.div_ulp(fa.sub_ulp(fb)), ivl::UNIT) else {
                    continue;
                };
                let blend = |a: Ivl, b: Ivl, t: Ivl| a.add_ulp(t.mul_ulp(b.sub_ulp(a)));
                let h = zip(a, b, |a, b| blend(a, b, t));
                let Some(box_) = project_bounds(proj, core::iter::once(h))? else {
                    continue;
                };
                let footprint = if vertical {
                    [box_[1], box_[3]]
                } else {
                    [box_[0], box_[2]]
                };
                if footprint[0] < along[0] || footprint[1] > along[1] {
                    continue;
                }
                let half = ivl::at(0.5);
                let weights = if along_u { [t, half] } else { [half, t] };
                let params = zip(tile.uv, weights, |range, weight| {
                    let [lo, hi] = range.map(ivl::at);
                    blend(lo, hi, weight)
                });
                if params.iter().any(|r| !r.is_finite())
                    || !self.trim_clear(params.map(pair), budget)?
                    || self.inside(params.map(midpoint), budget)? != Some(true)
                {
                    continue;
                }
                let [x, y, z, w] = h;
                let world = [x, y, z].map(|r| r.div_ulp(w));
                if world.iter().all(|r| r.is_finite()) && visible_box(world.map(pair), budget)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// The box of the controls' Cartesian points.
fn projected_bounds(controls: &[Homogeneous]) -> Result<[f64; 4]> {
    let mut result = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for point in controls {
        let point = project(*point).ok_or_else(|| bad("Form rational bound is nonfinite"))?;
        result[0] = result[0].min(point.x);
        result[1] = result[1].min(point.y);
        result[2] = result[2].max(point.x);
        result[3] = result[3].max(point.y);
    }
    if result.iter().any(|value| !value.is_finite()) {
        return Err(bad("empty Form rational bound"));
    }
    Ok(result)
}

/// An exact unit-weight isoparametric segment, whose boundary and winding need no
/// subdivision near a side (ordinary fitted faces have them).
fn axis_aligned_trim(controls: &[Homogeneous]) -> Option<[[f64; 2]; 2]> {
    let [a, b] = controls else { return None };
    (a[3] == 1.0
        && b[3] == 1.0
        && a.iter().chain(b).all(|x| x.is_finite())
        && (a[0] == b[0] || a[1] == b[1]))
        .then_some([[a[0], a[1]], [b[0], b[1]]])
}

/// Whether an exact trim crosses the rightward ray from `query` an odd number of times;
/// `None` where it cannot tell.
fn ray_crosses(
    controls: &[Homogeneous],
    query: [f64; 2],
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<bool>> {
    spend(budget, controls.len() * (controls.len() + 1) / 2)?;
    if let Some([a, b]) = axis_aligned_trim(controls) {
        if a.into_iter()
            .zip(b)
            .zip(query)
            .all(|((a, b), q)| a.min(b) <= q && q <= a.max(b))
        {
            return Ok(None);
        }
        return Ok(Some(
            a[0] > query[0] && (a[1] > query[1]) != (b[1] > query[1]),
        ));
    }
    // A strict comparison with a representable query survives correctly rounded division;
    // equality, a rounded end's included, does not decide.
    let bounds = projected_bounds(controls)?;
    if bounds[2] < query[0] || bounds[1] > query[1] || bounds[3] < query[1] {
        return Ok(Some(false));
    }
    for endpoint in [controls.first(), controls.last()].into_iter().flatten() {
        let point = project(*endpoint).ok_or_else(|| bad("invalid exact Form trim endpoint"))?;
        if [point.x, point.y] == query {
            return Ok(None);
        }
    }
    let coefficients: Vec<Control> = controls.iter().map(enclosed_control).collect();
    parity_through(
        &coefficients,
        query.map(ivl::at),
        query,
        0,
        MAX_DEPTH.saturating_sub(depth),
        budget,
    )
}

/// Whether an exact trim certainly misses the closed `rect`.
fn curve_clear(
    controls: &[Homogeneous],
    rect: [f64; 4],
    budget: &mut Budget,
    depth: usize,
) -> Result<bool> {
    spend(budget, controls.len() * (controls.len() + 1) / 2)?;
    if let Some([a, b]) = axis_aligned_trim(controls) {
        return Ok(disjoint(
            [
                a[0].min(b[0]),
                a[1].min(b[1]),
                a[0].max(b[0]),
                a[1].max(b[1]),
            ],
            rect,
        ));
    }
    let enclosed: Vec<Control> = controls.iter().map(enclosed_control).collect();
    enclosure::curve_clear(&enclosed, rect, budget, depth)
}

/// Whether a material point whose screen enclosure is inside the region passes `visible`.
fn witness_visible<V>(
    proj: &Projection,
    region: &impl RegionBoundary,
    world: Homogeneous,
    enclosed: Control,
    budget: &mut Budget,
    visible: &mut V,
) -> Result<bool>
where
    V: FnMut(Point3, &mut Budget) -> Result<bool>,
{
    let point =
        project(world).ok_or_else(|| bad("invalid exact Form material visibility witness"))?;
    let screen = project_bounds(proj, core::iter::once(enclosed))?
        .ok_or_else(|| bad("Form material visibility witness changed camera coverage"))?;
    if region_contains_box(region, screen) {
        visible(point, budget)
    } else {
        Ok(false)
    }
}

fn split_curve(
    controls: &[Homogeneous],
    fraction: f64,
) -> Result<(Vec<Homogeneous>, Vec<Homogeneous>)> {
    if !valid_controls(controls) {
        return Err(bad("invalid Form Bezier coefficients"));
    }
    split(controls, fraction).map_err(FormsError::from)
}

/// The two halves of a tile across `axis` at its representable middle, their enclosures
/// split from the parent's at that very cut.
pub(super) fn split_tile(tile: &Tile, axis: usize, budget: &mut Budget) -> Result<[Tile; 2]> {
    let [start, end] = *tile
        .uv
        .get(axis)
        .ok_or_else(|| bad("invalid Form tensor split direction"))?;
    let middle = start.midpoint(end);
    if !(start < middle && middle < end) {
        return Err(bad(
            "Form surface has no representable interior cut in its native interval",
        ));
    }
    let fraction = if two_sum(middle, -start) == two_sum(end, -middle) {
        ivl::at(0.5)
    } else {
        // The rounded middle can lie at another fraction of the parent: both restrictions
        // use that very cut, scaled first for a huge span.
        let [a, b, m] = [start, end, middle].map(ivl::at);
        let [a, b, m] = if (end - start).is_finite() {
            [a, b, m]
        } else {
            [a, b, m].map(|x| ivl::scale(x, 0.5))
        };
        ivl::intersect(m.sub_ulp(a).div_ulp(b.sub_ulp(a)), ivl::UNIT)
            .ok_or_else(|| bad("unresolved Form tensor split fraction"))?
    };
    if !fraction.is_finite() || fraction.lo <= 0.0 || fraction.hi >= 1.0 {
        return Err(bad("unresolved Form tensor split fraction"));
    }
    let nominal = fraction.lo.midpoint(fraction.hi);
    let [p, q] = tile.degree;
    let mut nets = [Vec::new(), Vec::new()];
    if axis == 0 {
        for row in tile.controls.chunks_exact(p + 1) {
            let (left, right) = split_curve(row, nominal)?;
            nets[0].extend(left);
            nets[1].extend(right);
        }
    } else {
        nets = [
            vec![[0.0; 4]; tile.controls.len()],
            vec![[0.0; 4]; tile.controls.len()],
        ];
        for i in 0..=p {
            let column = (0..=q)
                .map(|j| {
                    tile.controls
                        .get(j * (p + 1) + i)
                        .copied()
                        .ok_or_else(|| bad("missing Form surface column"))
                })
                .collect::<Result<Vec<_>>>()?;
            let (left, right) = split_curve(&column, nominal)?;
            for (net, points) in nets.iter_mut().zip([left, right]) {
                for (j, point) in points.into_iter().enumerate() {
                    *net.get_mut(j * (p + 1) + i)
                        .ok_or_else(|| bad("missing split Form surface coefficient"))? = point;
                }
            }
        }
    }
    let mut low = tile.uv;
    let mut high = tile.uv;
    low.get_mut(axis)
        .ok_or_else(|| bad("invalid Form tensor split direction"))?[1] = middle;
    high.get_mut(axis)
        .ok_or_else(|| bad("invalid Form tensor split direction"))?[0] = middle;
    let [left, right] = nets;
    let source: Vec<Control> = match &tile.enclosed {
        Some(bounds) => bounds.clone(),
        None => tile.bounded_controls().collect(),
    };
    let [a, b] = split_native_tensor(&source, [p + 1, q + 1], axis, fraction, budget)?;
    Ok([
        Tile {
            degree: tile.degree,
            uv: low,
            enclosed: Tile::restriction(&left, a)?,
            controls: left,
        },
        Tile {
            degree: tile.degree,
            uv: high,
            enclosed: Tile::restriction(&right, b)?,
            controls: right,
        },
    ])
}

fn eval_curve(controls: &[Homogeneous], fraction: f64) -> Result<Homogeneous> {
    let (left, _) = split(controls, fraction).map_err(FormsError::from)?;
    left.last()
        .copied()
        .filter(|point| point.iter().all(|x| x.is_finite()) && point[3] >= f64::MIN_POSITIVE)
        .ok_or_else(|| bad("invalid Form surface witness"))
}

/// The tile's nominal homogeneous point at `local`.
pub(super) fn eval_tile(tile: &Tile, local: [f64; 2]) -> Result<Homogeneous> {
    let rows = tile
        .controls
        .chunks_exact(tile.degree[0] + 1)
        .map(|row| eval_curve(row, local[0]))
        .collect::<Result<Vec<_>>>()?;
    eval_curve(&rows, local[1])
}

/// The enclosure of the tile's homogeneous point at `local`, before the weight divides.
fn enclosed_tile_value(tile: &Tile, local: [f64; 2]) -> Result<Control> {
    let [u, v] = local.map(ivl::at);
    let [p, q] = tile.degree;
    if p > MAX_DEGREE || q > MAX_DEGREE {
        return Err(bad("invalid Form witness degree"));
    }
    let mut source = tile.bounded_controls();
    let mut outputs = Vec::with_capacity(q + 1);
    for _ in 0..=q {
        let mut row = Vec::with_capacity(p + 1);
        for _ in 0..=p {
            row.push(
                source
                    .next()
                    .ok_or_else(|| bad("missing Form witness coefficient"))?,
            );
        }
        outputs.push(value_in_place(&mut row, u).ok_or_else(|| bad("missing Form witness row"))?);
    }
    value_in_place(&mut outputs, v).ok_or_else(|| bad("missing Form witness controls"))
}

fn project_tile(proj: &Projection, tile: &Tile) -> Result<Option<[f64; 4]>> {
    project_bounds(proj, tile.bounded_controls())
}

#[cfg(test)]
#[path = "visibility_tests.rs"]
mod tests;
