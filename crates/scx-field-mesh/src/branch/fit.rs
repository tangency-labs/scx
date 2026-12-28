// Written for solidcorex.
//! Fit each shared vertex against all its active constraints.
//! Connectivity and uncertainty are fixed before this optional step.
use super::{Build, Error, MeshError, Vec3, norm, sub};

fn dot([x, y, z]: Vec3, [a, b, c]: Vec3) -> f64 {
    x * a + y * b + z * c
}
fn cross([x, y, z]: Vec3, [a, b, c]: Vec3) -> Vec3 {
    [y * c - z * b, z * a - x * c, x * b - y * a]
}
fn add(p: Vec3, q: Vec3, k: f64) -> Vec3 {
    let [x, y, z] = q;
    [p[0] + k * x, p[1] + k * y, p[2] + k * z]
}

fn at(points: &[Vec3], id: u32) -> Result<Vec3, MeshError> {
    points
        .get(id as usize)
        .copied()
        .ok_or(MeshError::InvalidInput)
}

impl Build<'_, '_> {
    // Solve the linearized constraints in the orthogonal complement of
    // earlier rows. A small pivot gives an unreliable seam direction.
    fn project(
        &mut self,
        start: Vec3,
        mut p: Vec3,
        mask: u64,
        radius: f64,
    ) -> Result<Option<Vec3>, MeshError> {
        for _ in 0..4 {
            let mut basis = [[0.; 3]; 3];
            let mut delta = [0.; 3];
            let mut bits = mask;
            for row in 0..mask.count_ones() as usize {
                self.work.step()?;
                let i = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let &f = self.fields.get(i).ok_or(MeshError::InvalidInput)?;
                let g = match self.work.gradient(f, p) {
                    Ok(g) if g.iter().all(|x| x.is_finite()) => g,
                    Ok(_) => return Err(MeshError::InvalidInput),
                    Err(Error::Unsupported | Error::Unknown) => return Ok(None),
                    Err(e) => return Err(MeshError::Field(e)),
                };
                let value = match self.work.sample(f, p) {
                    Ok(value) => value,
                    Err(Error::Unsupported | Error::Unknown) => return Ok(None),
                    Err(e) => return Err(MeshError::Field(e)),
                };
                if !value.is_finite() {
                    return Err(MeshError::InvalidInput);
                }
                let mut v = g;
                for &normal in basis.iter().take(row) {
                    v = add(v, normal, -dot(v, normal));
                }
                let len = norm(v);
                if !len.is_normal() || len <= norm(g) * 0.015 {
                    return Ok(None);
                }
                let dir = v.map(|x| x / len);
                *basis.get_mut(row).ok_or(MeshError::InvalidInput)? = dir;
                delta = add(delta, dir, (-value - dot(g, delta)) / len);
            }
            p = add(p, delta, 1.);
            if !p.iter().all(|x| x.is_finite()) || norm(sub(p, start)) > radius {
                return Ok(None);
            }
            if norm(delta) <= radius * 1.0e-9 {
                return Ok(Some(p));
            }
        }
        Ok(None)
    }

    fn fit_vertex(
        &mut self,
        original: &[Vec3],
        masks: &[u64],
        i: usize,
        fan: &[[u32; 2]],
        radius: f64,
    ) -> Result<(), MeshError> {
        let &mask = masks.get(i).ok_or(MeshError::InvalidInput)?;
        if !(1..=3).contains(&mask.count_ones()) {
            return Ok(());
        }
        let &p = original.get(i).ok_or(MeshError::InvalidInput)?;
        let &current = self.mesh.vertices.get(i).ok_or(MeshError::InvalidInput)?;
        // Slide along a patch or crease only when its neighbours carry
        // every defining constraint. Each fan neighbour occurs once as a.
        let mut offset = [0.; 3];
        let mut count = 0u32;
        for &[a, _] in fan {
            self.work.step()?;
            let &other = masks.get(a as usize).ok_or(MeshError::InvalidInput)?;
            if other & mask == mask {
                offset = add(offset, sub(at(&self.mesh.vertices, a)?, current), 1.);
                count += 1;
            }
        }
        let start = if count >= 2 && mask.count_ones() < 3 {
            add(current, offset, 0.55 / f64::from(count))
        } else {
            p
        };
        let Some(target) = self.project(p, start, mask, radius)? else {
            return Ok(());
        };
        if target == current
            || target
                .iter()
                .zip(self.domain.min)
                .zip(self.domain.max)
                .any(|((&x, lo), hi)| x <= lo || x >= hi)
        {
            return Ok(());
        }
        // Test against the original normals, using already accepted
        // positions for earlier neighbours. The last move on a triangle
        // therefore checks its final shape.
        for &[a, b] in fan {
            self.work.step()?;
            let before = cross(sub(at(original, a)?, p), sub(at(original, b)?, p));
            let after = cross(
                sub(at(&self.mesh.vertices, a)?, target),
                sub(at(&self.mesh.vertices, b)?, target),
            );
            let area2 = dot(before, before);
            let alignment = dot(before, after);
            if !area2.is_normal() || !alignment.is_finite() || alignment < 0.02 * area2 {
                return Ok(());
            }
        }
        *self
            .mesh
            .vertices
            .get_mut(i)
            .ok_or(MeshError::InvalidInput)? = target;
        Ok(())
    }

    pub(super) fn fit_vertices(&mut self, diagonal: f64) -> Result<(), MeshError> {
        let mut masks = vec![0u64; self.mesh.vertices.len()];
        for (key, &id) in &self.index {
            self.work.step()?;
            *masks.get_mut(id as usize).ok_or(MeshError::InvalidInput)? = key.zeros;
        }
        let mut fans = vec![Vec::new(); masks.len()];
        for &[a, b, c] in &self.mesh.triangles {
            self.work.step()?;
            for [x, y, z] in [[a, b, c], [b, c, a], [c, a, b]] {
                fans.get_mut(x as usize)
                    .ok_or(MeshError::InvalidInput)?
                    .push([y, z]);
            }
        }
        let original = self.mesh.vertices.clone();
        for _ in 0..3 {
            for (i, fan) in fans.iter().enumerate() {
                self.work.step()?;
                self.fit_vertex(&original, &masks, i, fan, diagonal * 0.45)?;
            }
        }
        Ok(())
    }
}
