// Written for solidcorex. Apache-2.0.
//! Single-thread comparison for the hand-run device check only. The
//! benchmark consumes the same packed nodes and cells as filter.wgsl.
use std::{
    hint::black_box,
    io::{self, Read, Write},
    time::Instant,
};

type Node = [i32; 8];
type Query = [i32; 4];

// Return the nonnegative gap and both blocked directions for this axis,
// conditional on the other two axes overlapping.
fn axis(lo: i32, hi: i32, q: i32) -> (i32, u32) {
    let a = lo - (q + 1);
    let b = q - hi;
    (
        a.max(b).max(0),
        u32::from(b <= 0) | (u32::from(a <= 0) << 1),
    )
}

fn mask(nodes: &[Node], [x, y, z, radius]: Query) -> u32 {
    if !(0..=32767).contains(&radius) {
        return 0;
    }
    let mut free = 63;
    let mut i = 0;
    while let Some(&[a, b, c, end, d, e, f, leaf]) = nodes.get(i) {
        let (dx, mx) = axis(a, d, x);
        let (dy, my) = axis(b, e, y);
        let (dz, mz) = axis(c, f, z);
        // The second clause runs only when all three squares and their
        // unsigned sum fit. All differences are bounded by 2^29 + 1.
        let far = dx.max(dy).max(dz) > radius
            || (dx * dx) as u32 + (dy * dy) as u32 + (dz * dz) as u32 > (radius * radius) as u32;
        let mut hits = 0;
        if dy == 0 && dz == 0 {
            hits |= mx;
        }
        if dx == 0 && dz == 0 {
            hits |= my << 2;
        }
        if dx == 0 && dy == 0 {
            hits |= mz << 4;
        }
        if leaf != 0 {
            free &= !hits;
            if !far || free == 0 {
                return 0;
            }
        } else if far && free & hits == 0 {
            i = end as usize;
            continue;
        }
        i += 1;
    }
    free
}

fn rows<const WIDTH: usize>(input: &mut impl Read, limit: u32) -> io::Result<Vec<[i32; WIDTH]>> {
    let mut word = [0; 4];
    input.read_exact(&mut word)?;
    let count = u32::from_le_bytes(word);
    if count == 0 || count > limit {
        return Err(io::Error::other("invalid benchmark size"));
    }
    let mut rows = vec![[0; WIDTH]; count as usize];
    for row in &mut rows {
        for value in row {
            input.read_exact(&mut word)?;
            *value = i32::from_le_bytes(word);
            if value.unsigned_abs() > 1 << 28 {
                return Err(io::Error::other("out of range benchmark word"));
            }
        }
    }
    Ok(rows)
}

#[allow(
    clippy::disallowed_types,
    reason = "Only the optional mask benchmark reads the wall clock."
)]
pub(super) fn run(mut input: impl Read, mut out: impl Write) -> io::Result<()> {
    let nodes: Vec<Node> = rows(&mut input, 131_071)?;
    for (i, &[_, _, _, end, ..]) in nodes.iter().enumerate() {
        if end <= i as i32 || end as usize > nodes.len() {
            return Err(io::Error::other("invalid subtree end"));
        }
    }
    let cells: Vec<Query> = rows(&mut input, 65_536)?;
    let mut result = vec![0; cells.len()];
    let mut trial = || {
        let start = Instant::now();
        for (value, &q) in result.iter_mut().zip(black_box(&cells)) {
            *value = mask(&nodes, q);
        }
        black_box(&result);
        start.elapsed().as_secs_f64()
    };
    trial();
    for _ in 0..11 {
        out.write_all(&trial().to_le_bytes())?;
    }
    for value in result {
        out.write_all(&value.to_le_bytes())?;
    }
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strict_ball_and_ray_tests() {
        let cube = [[-1024, -1024, -1024, 1, 1024, 1024, 1024, 1]];
        assert_eq!(mask(&cube, [0, 0, 0, 0]), 0);
        assert_eq!(mask(&cube, [2048, 0, 0, 1024]), 0);
        assert_eq!(mask(&cube, [2049, 0, 0, 1024]), 61);
        assert_eq!(mask(&cube, [-2050, 0, 0, 1024]), 62);
        assert_eq!(mask(&cube, [1027, 1028, 0, 5]), 0);
        assert_eq!(mask(&cube, [33791, 33791, 33791, 32767]), 63);
        assert_eq!(mask(&cube, [1 << 28, 0, 0, -1]), 0);
    }
}
