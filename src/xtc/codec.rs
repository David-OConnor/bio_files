//! XTC coordinate compression, bit-compatible with GROMACS' `xdr3dfcoord`. Coordinates are
//! scaled by a precision and rounded to integers. Each atom is stored either as a full integer
//! triplet relative to the frame's minimum, or, in runs, as a small difference from the previous
//! atom.

use std::{
    array::from_fn,
    io::{self, ErrorKind},
};

/// Approximately 2^(i/3), so that 3 values below `MAGIC_INTS[i]` fit in `i` bits.
const MAGIC_INTS: [i32; 73] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256,
    322, 406, 512, 645, 812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321,
    13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031, 131072, 165140, 208063,
    262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122, 1664510, 2097152, 2642245,
    3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];
const FIRST_IDX: usize = 9;
/// GROMACS can index past the table's end for implausibly sparse coordinates; we clamp to this.
const LAST_IDX: usize = MAGIC_INTS.len() - 1;

/// Scaled coordinates must stay below this.
const MAX_ABS: f64 = (i32::MAX - 2) as f64;
/// Run lengths are stored in 5 bits, as atoms × 3.
const MAX_RUN: usize = 8 * 3;

/// Stored ahead of the compressed bytes.
#[derive(Clone, Copy, Debug)]
pub(super) struct CoordParams {
    pub precision: f32,
    pub minint: [i32; 3],
    pub maxint: [i32; 3],
    pub smallidx: i32,
}

#[derive(Default)]
struct BitWriter {
    bytes: Vec<u8>,
    acc: u64,
    /// Bits in `acc` not yet in `bytes`. Under 8 between writes.
    num_bits: u32,
}

impl BitWriter {
    /// Writes the low `num_bits` (≤ 32) of `value`, most significant first.
    fn write(&mut self, num_bits: u32, value: u32) {
        self.acc = (self.acc << num_bits) | (u64::from(value) & ((1 << num_bits) - 1));
        self.num_bits += num_bits;

        while self.num_bits >= 8 {
            self.num_bits -= 8;
            self.bytes.push((self.acc >> self.num_bits) as u8);
        }
        self.acc &= (1 << self.num_bits) - 1;
    }

    /// Pads the last byte with zeros.
    fn finish(mut self) -> Vec<u8> {
        if self.num_bits > 0 {
            self.bytes.push((self.acc << (8 - self.num_bits)) as u8);
        }

        self.bytes
    }
}

struct BitReader<'a> {
    bytes: &'a [u8],
    pos: usize,
    acc: u64,
    num_bits: u32,
}

impl<'a> BitReader<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            pos: 0,
            acc: 0,
            num_bits: 0,
        }
    }

    /// Reads `num_bits` (≤ 32), most significant first.
    fn read(&mut self, num_bits: u32) -> io::Result<u32> {
        while self.num_bits < num_bits {
            let Some(&b) = self.bytes.get(self.pos) else {
                return Err(invalid("compressed coordinates end early"));
            };
            self.pos += 1;
            self.acc = (self.acc << 8) | u64::from(b);
            self.num_bits += 8;
        }

        self.num_bits -= num_bits;
        let result = (self.acc >> self.num_bits) & ((1 << num_bits) - 1);
        self.acc &= (1 << self.num_bits) - 1;

        Ok(result as u32)
    }
}

fn invalid(msg: &str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, format!("XTC: {msg}"))
}

/// Bits to hold `size`.
fn size_of_int(size: u32) -> u32 {
    u32::BITS - size.leading_zeros()
}

/// Bits to hold the product of `sizes`.
fn size_of_ints(sizes: [u32; 3]) -> u32 {
    let product = sizes.iter().map(|&s| u128::from(s)).product::<u128>();

    u128::BITS - product.leading_zeros()
}

/// Full-coordinate bit widths: per axis if any size is too large to multiply, else `None`
/// with the combined width.
fn full_widths(sizeint: [u32; 3]) -> (Option<[u32; 3]>, u32) {
    if sizeint.iter().any(|&s| s > 0xff_ffff) {
        (Some(sizeint.map(size_of_int)), 0)
    } else {
        (None, size_of_ints(sizeint))
    }
}

/// Writes `nums` as one mixed-radix number of `num_bits` bits: its bytes, least significant first.
fn write_ints(w: &mut BitWriter, num_bits: u32, sizes: [u32; 3], nums: [u32; 3]) {
    let value = (u128::from(nums[0]) * u128::from(sizes[1]) + u128::from(nums[1]))
        * u128::from(sizes[2])
        + u128::from(nums[2]);
    let bytes = value.to_le_bytes();
    let num_bytes = ((u128::BITS - value.leading_zeros()).div_ceil(8) as usize).max(1);

    if num_bits as usize >= num_bytes * 8 {
        for &b in &bytes[..num_bytes] {
            w.write(8, b.into());
        }

        let mut rest = num_bits - num_bytes as u32 * 8;
        while rest > 0 {
            let n = rest.min(32);
            w.write(n, 0);
            rest -= n;
        }
    } else {
        for &b in &bytes[..num_bytes - 1] {
            w.write(8, b.into());
        }
        w.write(
            num_bits - (num_bytes as u32 - 1) * 8,
            bytes[num_bytes - 1].into(),
        );
    }
}

fn read_ints(r: &mut BitReader, num_bits: u32, sizes: [u32; 3]) -> io::Result<[u32; 3]> {
    let mut value = 0u128;
    let mut shift = 0;
    let mut rest = num_bits;
    while rest > 8 {
        value |= u128::from(r.read(8)?) << shift;
        shift += 8;
        rest -= 8;
    }
    if rest > 0 {
        value |= u128::from(r.read(rest)?) << shift;
    }

    let [_, s1, s2] = sizes.map(u128::from);
    let n2 = value % s2;
    value /= s2;
    let n1 = value % s1;

    Ok([(value / s1) as u32, n1 as u32, n2 as u32])
}

/// Within `limit` on all axes.
fn within(a: [i32; 3], b: [i32; 3], limit: i32) -> bool {
    (0..3).all(|k| (i64::from(a[k]) - i64::from(b[k])).abs() < i64::from(limit))
}

/// Tracks the small-difference bit width, which adapts as compression proceeds.
struct SmallState {
    idx: usize,
    /// Half of `MAGIC_INTS[idx]`: the offset small differences are stored with.
    num: i32,
    /// Half of `MAGIC_INTS[idx - 1]`.
    smaller: i32,
}

impl SmallState {
    fn new(idx: usize) -> Self {
        Self {
            idx,
            num: MAGIC_INTS[idx] / 2,
            smaller: MAGIC_INTS[FIRST_IDX.max(idx - 1)] / 2,
        }
    }

    fn size(&self) -> u32 {
        MAGIC_INTS[self.idx] as u32
    }

    fn shift(&mut self, by: i32) -> io::Result<()> {
        let idx = self.idx as i32 + by;
        if !(FIRST_IDX as i32..=LAST_IDX as i32).contains(&idx) {
            return Err(invalid("small-coordinate index out of range"));
        }
        self.idx = idx as usize;

        if by < 0 {
            self.num = self.smaller;
            self.smaller = if self.idx > FIRST_IDX {
                MAGIC_INTS[self.idx - 1] / 2
            } else {
                0
            };
        } else if by > 0 {
            self.smaller = self.num;
            self.num = MAGIC_INTS[self.idx] / 2;
        }

        Ok(())
    }
}

pub(super) fn compress(coords: &[[f32; 3]], precision: f32) -> io::Result<(CoordParams, Vec<u8>)> {
    let natoms = coords.len();

    let mut ints = Vec::with_capacity(natoms);
    let mut minint = [i32::MAX; 3];
    let mut maxint = [i32::MIN; 3];
    // Smallest difference between consecutive atoms, summed over axes. GROMACS sums in 32-bit
    // ints, which wrap for sparse coordinates; we match it here, and below.
    let mut mindiff = i32::MAX;
    let mut prev = [0i32; 3];
    for (i, c) in coords.iter().enumerate() {
        let mut lint = [0; 3];
        for k in 0..3 {
            let lf = if c[k] >= 0. {
                c[k] * precision + 0.5
            } else {
                c[k] * precision - 0.5
            };
            if !(f64::from(lf.abs()) <= MAX_ABS) {
                return Err(io::Error::new(
                    ErrorKind::InvalidInput,
                    format!(
                        "XTC: coordinate {} too large for precision {precision}",
                        c[k]
                    ),
                ));
            }

            lint[k] = lf as i32;
            minint[k] = minint[k].min(lint[k]);
            maxint[k] = maxint[k].max(lint[k]);
        }

        let diff = (0..3).fold(0i32, |sum, k| {
            sum.wrapping_add(prev[k].wrapping_sub(lint[k]).wrapping_abs())
        });
        if i > 0 {
            mindiff = mindiff.min(diff);
        }

        prev = lint;
        ints.push(lint);
    }

    if (0..3).any(|k| f64::from(maxint[k] as f32 - minint[k] as f32) >= MAX_ABS) {
        return Err(io::Error::new(
            ErrorKind::InvalidInput,
            "XTC: coordinate range too large for precision",
        ));
    }

    let sizeint: [u32; 3] = from_fn(|k| (i64::from(maxint[k]) - i64::from(minint[k]) + 1) as u32);
    let (bitsizeint, bitsize) = full_widths(sizeint);

    let mut smallidx = FIRST_IDX;
    while smallidx < LAST_IDX && MAGIC_INTS[smallidx] < mindiff {
        smallidx += 1;
    }
    let params = CoordParams {
        precision,
        minint,
        maxint,
        smallidx: smallidx as i32,
    };

    // These bound how far the small width can shift in this frame.
    let max_idx = LAST_IDX.min(smallidx + 8);
    let min_idx = max_idx - 8;
    let larger = MAGIC_INTS[max_idx] / 2;

    let mut small = SmallState::new(smallidx);
    let mut w = BitWriter::default();
    let mut prev_run = None;
    let mut prev = [0; 3];
    let mut run_coords = [0u32; MAX_RUN];

    let mut i = 0;
    while i < natoms {
        let mut is_smaller = if small.idx < max_idx && i >= 1 && within(ints[i], prev, larger) {
            1
        } else if small.idx > min_idx {
            -1
        } else {
            0
        };

        // Swap the first two atoms of a run; this compresses water better.
        let mut is_small = i + 1 < natoms && within(ints[i], ints[i + 1], small.num);
        if is_small {
            ints.swap(i, i + 1);
        }

        let full: [u32; 3] = from_fn(|k| ints[i][k].wrapping_sub(minint[k]) as u32);
        match bitsizeint {
            Some(widths) => {
                for k in 0..3 {
                    w.write(widths[k], full[k]);
                }
            }
            None => write_ints(&mut w, bitsize, sizeint, full),
        }
        prev = ints[i];
        i += 1;

        if !is_small && is_smaller == -1 {
            is_smaller = 0;
        }

        let mut run = 0;
        while is_small && run < MAX_RUN {
            let this = ints[i];
            let dist_sq = (0..3).fold(0i32, |sum, k| {
                let d = this[k].wrapping_sub(prev[k]);
                sum.wrapping_add(d.wrapping_mul(d))
            });
            if is_smaller == -1 && dist_sq >= small.smaller.wrapping_mul(small.smaller) {
                is_smaller = 0;
            }

            for k in 0..3 {
                run_coords[run + k] = (this[k] - prev[k] + small.num) as u32;
            }
            run += 3;

            prev = this;
            i += 1;
            is_small = i < natoms && within(ints[i], prev, small.num);
        }

        if prev_run != Some(run) || is_smaller != 0 {
            prev_run = Some(run);
            w.write(1, 1);
            w.write(5, (run as i32 + is_smaller + 1) as u32);
        } else {
            w.write(1, 0);
        }

        for c in run_coords[..run].chunks_exact(3) {
            write_ints(
                &mut w,
                small.idx as u32,
                [small.size(); 3],
                [c[0], c[1], c[2]],
            );
        }

        if is_smaller != 0 {
            small.shift(is_smaller)?;
        }
    }

    Ok((params, w.finish()))
}

/// Inverse of `compress`.
pub(super) fn decompress(
    data: &[u8],
    natoms: usize,
    params: &CoordParams,
) -> io::Result<Vec<[f32; 3]>> {
    let CoordParams {
        precision,
        minint,
        maxint,
        smallidx,
    } = *params;

    let sizeint: [u32; 3] = from_fn(|k| (i64::from(maxint[k]) - i64::from(minint[k]) + 1) as u32);
    if sizeint.contains(&0) {
        return Err(invalid("bad coordinate bounds"));
    }
    let (bitsizeint, bitsize) = full_widths(sizeint);

    if !(FIRST_IDX as i32..=LAST_IDX as i32).contains(&smallidx) {
        return Err(invalid("small-coordinate index out of range"));
    }
    let mut small = SmallState::new(smallidx as usize);

    // Matches GROMACS' float rounding.
    let inv_precision = (1. / f64::from(precision)) as f32;
    let to_float = |c: [i32; 3]| c.map(|v| v as f32 * inv_precision);

    let mut r = BitReader::new(data);
    let mut result = Vec::with_capacity(natoms);
    let mut run = 0;
    while result.len() < natoms {
        let full = match bitsizeint {
            Some(widths) => [r.read(widths[0])?, r.read(widths[1])?, r.read(widths[2])?],
            None => read_ints(&mut r, bitsize, sizeint)?,
        };
        let mut prev: [i32; 3] = from_fn(|k| (full[k] as i32).wrapping_add(minint[k]));

        let mut is_smaller = 0;
        if r.read(1)? == 1 {
            run = r.read(5)? as i32;
            is_smaller = run % 3;
            run -= is_smaller;
            is_smaller -= 1;
        }

        if run == 0 {
            result.push(to_float(prev));
        }
        for k in (0..run).step_by(3) {
            let diff = read_ints(&mut r, small.idx as u32, [small.size(); 3])?;
            let mut this: [i32; 3] = from_fn(|j| {
                (diff[j] as i32)
                    .wrapping_add(prev[j])
                    .wrapping_sub(small.num)
            });

            if k == 0 {
                // The writer swapped these two atoms.
                std::mem::swap(&mut this, &mut prev);
                result.push(to_float(prev));
            } else {
                prev = this;
            }
            result.push(to_float(this));
        }

        small.shift(is_smaller)?;
    }

    if result.len() != natoms {
        return Err(invalid("more coordinates than atoms"));
    }

    Ok(result)
}
