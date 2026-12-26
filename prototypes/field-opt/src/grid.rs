// Written for solidcorex. Apache-2.0.
//! Prototype asset, independent of the SCFG codec. One scalar per square
//! millimetre, sampled at cell centres, with zero samples past all four edges.
use scx_field::{Aabb, Error, Field, Interval, Provider, Vec3, charge};
use scx_num::budget::{Budget, Stop};

/// A host registry with exactly one (id, revision) entry. The host owns
/// that binding and must assign a new revision when the asset changes.
pub struct Grid {
    key: (u64, u64),
    width: usize,
    height: usize,
    levels: Vec<Level>,
}

struct Level {
    width: usize,
    values: Vec<Interval>,
}

impl Level {
    fn at(&self, x: usize, y: usize) -> Interval {
        self.values[y * self.width + x]
    }

    fn parent(&self) -> Self {
        let height = self.values.len() / self.width;
        let width = self.width.div_ceil(2);
        let mut values = Vec::with_capacity(width * height.div_ceil(2));
        for y in (0..height).step_by(2) {
            for x in (0..self.width).step_by(2) {
                let mut range = Interval {
                    lo: f64::INFINITY,
                    hi: f64::NEG_INFINITY,
                };
                for j in y..(y + 2).min(height) {
                    for i in x..(x + 2).min(self.width) {
                        include(&mut range, self.at(i, j));
                    }
                }
                values.push(range);
            }
        }
        Self { width, values }
    }
}

fn include(total: &mut Interval, other: Interval) {
    total.lo = total.lo.min(other.lo);
    total.hi = total.hi.max(other.hi);
}

impl Provider for Grid {
    fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error> {
        if self.key == (id, revision) {
            Ok(self)
        } else {
            Err(Error::Missing)
        }
    }
}

// Index 0 is the ghost sample at -0.5. Compare with a representable half
// integer directly. floor(t + 0.5) can cross a crease by rounding.
fn left(t: f64, n: usize) -> usize {
    let i = (t as usize).min(n);
    (i + usize::from(t >= i as f64 + 0.5)).min(n)
}

fn support(lo: f64, hi: f64, n: usize) -> [usize; 2] {
    let first = if lo >= n as f64 + 0.5 {
        n + 1
    } else {
        left(lo, n)
    };
    let last = left(hi, n);
    [first, last + usize::from(hi > last as f64 - 0.5)]
}

const ZERO: Interval = Interval { lo: 0., hi: 0. };

impl Grid {
    /// Derive a deterministic host revision from the sample convention,
    /// dimensions and payload. This detects accidental file swaps. A
    /// 64-bit checksum can collide and does not authenticate a file.
    pub fn from_asset(id: u64, width: usize, height: usize, bytes: &[u8]) -> Result<Self, Error> {
        let mut grid = Self::decode((id, 0), width, height, bytes)?;
        // FNV-1a over a version tag, two little-endian u32 dimensions
        // (decode caps both at 512), then the exact on-disk doubles.
        let data = b"cell-centres-1mm-f64le-zero-v1"
            .iter()
            .copied()
            .chain((width as u32).to_le_bytes())
            .chain((height as u32).to_le_bytes())
            .chain(bytes.iter().copied());
        grid.key.1 = data.fold(0xcbf29ce484222325u64, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
        });
        Ok(grid)
    }

    /// Revision to put in the external node when exporting the field.
    pub fn revision(&self) -> u64 {
        self.key.1
    }

    /// Import a row-major, little-endian f64 array. Its shape and key are
    /// supplied out of band. Keep the experiment small and the arithmetic
    /// far from overflow, including for signed height measurements.
    pub fn decode(
        key: (u64, u64),
        width: usize,
        height: usize,
        bytes: &[u8],
    ) -> Result<Self, Error> {
        if width == 0 || height == 0 {
            return Err(Error::Invalid);
        }
        if width > 512 || height > 512 {
            return Err(Error::Limit);
        }
        if bytes.len() != width * height * 8 {
            return Err(Error::Invalid);
        }
        let stride = width + 2;
        let mut values = vec![ZERO; stride * (height + 2)];
        for (i, &chunk) in bytes.as_chunks::<8>().0.iter().enumerate() {
            let a = f64::from_le_bytes(chunk);
            if !a.is_finite() || a.abs() > 1e6 {
                return Err(Error::Invalid);
            }
            values[(1 + i / width) * stride + 1 + i % width] = Interval { lo: a, hi: a };
        }
        let mut levels = vec![Level {
            width: stride,
            values,
        }];
        while let Some(last) = levels.last() {
            if last.values.len() == 1 {
                break;
            }
            levels.push(last.parent());
        }
        Ok(Self {
            key,
            width,
            height,
            levels,
        })
    }

    fn point(
        &self,
        p: Vec3,
        gradient: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Vec3), Error> {
        charge(budget, stop, 1)?;
        if !p.iter().all(|x| x.is_finite()) {
            return Err(Error::Invalid);
        }
        let [x, y, _] = p;
        if x < -0.5 || x > self.width as f64 + 0.5 || y < -0.5 || y > self.height as f64 + 0.5 {
            return Ok((0., [0.; 3]));
        }
        let i = left(x, self.width);
        let j = left(y, self.height);
        let dx = x - i as f64;
        let dy = y - j as f64;
        if gradient && (dx.abs() == 0.5 || dy.abs() == 0.5) {
            return Err(Error::Unknown);
        }

        // Reserve all four visits before accessing the level. Match the
        // expanded graph's hat arithmetic and x-before-y summation order.
        charge(budget, stop, 4)?;
        let at = |i, j| self.levels[0].at(i, j).lo;
        let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i, j + 1), at(i + 1, j + 1)];
        let weights =
            |t: f64, k: usize| [k as f64 - 0.5, k as f64 + 0.5].map(|s| 1. - (t - s).abs());
        let [u, v] = weights(x, i);
        let [w, r] = weights(y, j);
        let lower = u * a + v * b;
        let upper = u * c + v * d;
        let grad = if gradient {
            [(b - a) * w + (d - c) * r, upper - lower, 0.]
        } else {
            [0.; 3]
        };
        Ok((lower * w + upper * r, grad))
    }
}

struct Window<'a> {
    x: [usize; 2],
    y: [usize; 2],
    budget: &'a mut Budget,
    stop: &'a Stop,
    range: Interval,
}

impl Window<'_> {
    // A pyramid cell is the half-open square [x,x+size) × [y,y+size).
    // Descend only along partially covered sides. The rectangle includes
    // both end indices, so non-power-of-two edges need no phantom samples.
    fn visit(&mut self, levels: &[Level], depth: usize, x: usize, y: usize) -> Result<(), Error> {
        let size = 1 << depth;
        if x > self.x[1] || x + size <= self.x[0] || y > self.y[1] || y + size <= self.y[0] {
            return Ok(());
        }
        charge(self.budget, self.stop, 1)?;
        if depth == 0
            || x >= self.x[0]
                && x + size <= self.x[1] + 1
                && y >= self.y[0]
                && y + size <= self.y[1] + 1
        {
            include(&mut self.range, levels[depth].at(x >> depth, y >> depth));
        } else {
            let half = size / 2;
            for j in [y, y + half] {
                for i in [x, x + half] {
                    self.visit(levels, depth - 1, i, j)?;
                }
            }
        }
        Ok(())
    }
}

impl Field for Grid {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        self.sample_with(p, &mut Budget::unlimited(), &Stop::new())
    }
    fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        self.gradient_with(p, &mut Budget::unlimited(), &Stop::new())
    }
    fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        self.bounds_with(b, &mut Budget::unlimited(), &Stop::new())
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        self.point(p, false, budget, stop).map(|v| v.0)
    }
    fn gradient_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        self.point(p, true, budget, stop).map(|v| v.1)
    }
    fn bounds_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        charge(budget, stop, 1)?;
        b.validate()?;
        if b.max[0] < -0.5
            || b.max[1] < -0.5
            || b.min[0] > self.width as f64 + 0.5
            || b.min[1] > self.height as f64 + 0.5
        {
            return Ok(ZERO);
        }
        let mut window = Window {
            x: support(b.min[0], b.max[0], self.width),
            y: support(b.min[1], b.max[1], self.height),
            budget,
            stop,
            range: Interval {
                lo: f64::INFINITY,
                hi: f64::NEG_INFINITY,
            },
        };
        window.visit(&self.levels, self.levels.len() - 1, 0, 0)?;
        let Interval { lo, hi } = window.range;
        // In real arithmetic the four weights form a convex combination.
        // With distances <= 1, subtraction and hat formation cost at most
        // 2 eps per weight. Each of the three pairwise weighted sums adds
        // two products and one addition. 64 eps times max(1, |sample|)
        // covers both passes including subnormals. Round endpoints out.
        let pad = 64. * f64::EPSILON * lo.abs().max(hi.abs()).max(1.);
        Ok(Interval {
            lo: (lo - pad).next_down(),
            hi: (hi + pad).next_up(),
        })
    }
}
