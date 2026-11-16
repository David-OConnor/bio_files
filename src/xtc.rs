//! Native reading and writing of GROMACS XTC trajectories: coordinates compressed to a fixed
//! precision. Frames load as [`DcdFrame`], in Å and fs.
//!
//! [Format reference](https://manual.gromacs.org/current/reference-manual/file-formats.html#xtc)

mod codec;

use std::{
    fs::{File, OpenOptions},
    io::{self, BufReader, BufWriter, ErrorKind, Read, Seek, SeekFrom, Write},
    path::Path,
    time::Instant,
};

use codec::CoordParams;
use lin_alg::f32::Vec3;

use crate::{
    FrameSlice,
    dcd::{DcdFrame, DcdUnitCell},
};

const XTC_MAGIC: i32 = 1995;
/// GROMACS 2023+, for large systems. Stores the compressed byte count as 64 bits.
const XTC_MAGIC_LARGE: i32 = 2023;
/// GROMACS writes the large format above this.
const XTC_1995_MAX_NATOMS: usize = 298_261_617;

/// 1 / precision is the coordinate resolution, in nm. The GROMACS default.
pub const DEFAULT_PRECISION: f32 = 1_000.;

/// Lightweight metadata about an XTC file.
pub struct XtcMetadata {
    pub num_atoms: usize,
    pub num_frames: usize,
    /// Time of the first frame, in ps.
    pub start_time: f32,
    /// Time of the last frame, in ps.
    pub end_time: f32,
    /// Time step between consecutive saved frames, in ps.  0 if < 2 frames.
    pub dt: f32,
}

impl XtcMetadata {
    /// Reads the first, second, and last frame headers, and infers the frame count from their
    /// steps, assuming a constant save interval. If they don't fit one, traverses all frame
    /// headers. Doesn't decompress coordinates.
    pub fn read(path: &Path) -> io::Result<Self> {
        let mut r = BufReader::new(File::open(path)?);
        let file_size = r.get_ref().metadata()?.len();

        let Some(first) = XtcHeader::read(&mut r)? else {
            return Ok(Self::from_headers(0, None, None, None));
        };

        r.seek(SeekFrom::Start(first.frame_size() as u64))?;
        let Some(second) = XtcHeader::read(&mut r)? else {
            return Ok(Self::from_headers(1, Some(&first), None, Some(&first)));
        };

        if let Some(last) = find_last_header(&mut r, first.natoms, file_size)?
            && let Some(num_frames) = frame_count(&first, &second, &last)
        {
            return Ok(Self::from_headers(
                num_frames,
                Some(&first),
                Some(&second),
                Some(&last),
            ));
        }

        let start = Instant::now();
        println!("Starting XTC frame scan to load metadata...");

        r.seek(SeekFrom::Start(0))?;

        let mut num_frames = 0;
        let mut last = first;
        while let Some(h) = XtcHeader::read(&mut r)? {
            last = h;
            num_frames += 1;

            r.seek_relative(h.data_size() as i64)?;
        }

        let elapsed = start.elapsed().as_millis();
        println!("Scan complete in {elapsed} ms");

        Ok(Self::from_headers(
            num_frames,
            Some(&first),
            Some(&second),
            Some(&last),
        ))
    }

    fn from_headers(
        num_frames: usize,
        first: Option<&XtcHeader>,
        second: Option<&XtcHeader>,
        last: Option<&XtcHeader>,
    ) -> Self {
        Self {
            num_atoms: first.map_or(0, |h| h.natoms),
            num_frames,
            start_time: first.map_or(0., |h| h.time),
            end_time: last.map_or(0., |h| h.time),
            dt: match (first, second) {
                (Some(a), Some(b)) => b.time - a.time,
                _ => 0.,
            },
        }
    }
}

/// One frame's header: everything before the coordinate data.
#[derive(Clone, Copy)]
struct XtcHeader {
    natoms: usize,
    step: i32,
    /// ps
    time: f32,
    /// nm. Rows are box vectors.
    cell: [[f32; 3]; 3],
    /// Compression parameters, and the compressed byte count. `None` for up to 9 atoms, which
    /// are stored uncompressed.
    compressed: Option<(CoordParams, usize)>,
    /// Bytes from the frame start.
    len: usize,
}

impl XtcHeader {
    /// `None` at end of file.
    fn read(r: &mut impl Read) -> io::Result<Option<Self>> {
        let magic = match xdr_i32(r) {
            Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(None),
            other => other?,
        };
        if magic != XTC_MAGIC && magic != XTC_MAGIC_LARGE {
            return Err(io::Error::new(
                ErrorKind::InvalidData,
                format!("XTC bad magic: expected {XTC_MAGIC}, got {magic}"),
            ));
        }

        let natoms = xdr_i32(r)? as usize;
        let step = xdr_i32(r)?;
        let time = xdr_f32(r)?;

        let mut cell = [[0.; 3]; 3];
        for v in cell.as_flattened_mut() {
            *v = xdr_f32(r)?;
        }

        if xdr_i32(r)? as usize != natoms {
            return Err(io::Error::new(
                ErrorKind::InvalidData,
                "XTC atom counts in a frame header don't match",
            ));
        }

        let mut result = Self {
            natoms,
            step,
            time,
            cell,
            compressed: None,
            len: 56,
        };

        if natoms <= 9 {
            return Ok(Some(result));
        }

        let precision = xdr_f32(r)?;
        let mut ints = [0; 7];
        for v in &mut ints {
            *v = xdr_i32(r)?;
        }
        let [min0, min1, min2, max0, max1, max2, smallidx] = ints;

        let num_bytes = if magic == XTC_MAGIC_LARGE {
            let mut b = [0; 8];
            r.read_exact(&mut b)?;
            result.len += 40;

            u64::from_be_bytes(b) as usize
        } else {
            result.len += 36;

            xdr_i32(r)? as u32 as usize
        };

        let params = CoordParams {
            precision,
            minint: [min0, min1, min2],
            maxint: [max0, max1, max2],
            smallidx,
        };
        result.compressed = Some((params, num_bytes));

        Ok(Some(result))
    }

    /// Bytes of coordinate data following the header. XDR pads it to 4 bytes.
    fn data_size(&self) -> usize {
        match self.compressed {
            Some((_, num_bytes)) => num_bytes.next_multiple_of(4),
            None => self.natoms * 12,
        }
    }

    fn frame_size(&self) -> usize {
        self.len + self.data_size()
    }

    /// Reads the coordinate data following this header. nm.
    fn read_coords(&self, r: &mut impl Read) -> io::Result<Vec<[f32; 3]>> {
        let Some((params, num_bytes)) = &self.compressed else {
            let mut result = vec![[0.; 3]; self.natoms];
            for v in result.as_flattened_mut() {
                *v = xdr_f32(r)?;
            }

            return Ok(result);
        };

        let mut data = vec![0; self.data_size()];
        r.read_exact(&mut data)?;

        codec::decompress(&data[..*num_bytes], self.natoms, params)
    }

    /// Reads the coordinate data following this header, as a frame in Å and fs.
    fn read_frame(&self, r: &mut impl Read) -> io::Result<DcdFrame> {
        // nm → Å. Like DCD, we keep box vector lengths only, from the origin.
        let to_ang = |v: [f32; 3]| Vec3::new(v[0] * 10., v[1] * 10., v[2] * 10.);
        let lengths = self.cell.map(|v| to_ang(v).magnitude());

        Ok(DcdFrame {
            // ps → fs
            time: f64::from(self.time) * 1_000.,
            atom_posits: self.read_coords(r)?.into_iter().map(to_ang).collect(),
            unit_cell: DcdUnitCell {
                bounds_low: Vec3::new_zero(),
                bounds_high: Vec3::new(lengths[0], lengths[1], lengths[2]),
            },
        })
    }
}

/// Searches back from the end of the file for a frame header whose frame ends there.
fn find_last_header(
    r: &mut BufReader<File>,
    natoms: usize,
    file_size: u64,
) -> io::Result<Option<XtcHeader>> {
    // Larger than any frame: uncompressed coordinates, plus header.
    let max_len = (natoms as u64 * 12 + 1_024) * 2;

    let mut chunk_len: u64 = 1 << 16;
    loop {
        // Frames are 4-byte aligned.
        let start = file_size.saturating_sub(chunk_len) & !3;
        r.seek(SeekFrom::Start(start))?;

        let mut buf = Vec::new();
        r.read_to_end(&mut buf)?;

        if buf.len() >= 8 {
            for offset in (0..buf.len() - 7).step_by(4).rev() {
                let word = |i: usize| i32::from_be_bytes(buf[i..i + 4].try_into().unwrap());

                let magic = word(offset);
                if (magic != XTC_MAGIC && magic != XTC_MAGIC_LARGE)
                    || word(offset + 4) as usize != natoms
                {
                    continue;
                }

                if let Ok(Some(h)) = XtcHeader::read(&mut &buf[offset..])
                    && start + (offset + h.frame_size()) as u64 == file_size
                {
                    return Ok(Some(h));
                }
            }
        }

        if start == 0 || chunk_len >= max_len {
            return Ok(None);
        }
        chunk_len = (chunk_len * 4).min(max_len);
    }
}

/// Frame count, assuming a constant save interval. `None` if the headers don't fit one.
fn frame_count(first: &XtcHeader, second: &XtcHeader, last: &XtcHeader) -> Option<usize> {
    let interval = i64::from(second.step) - i64::from(first.step);
    let span = i64::from(last.step) - i64::from(first.step);
    if interval > 0 && span >= 0 && span % interval == 0 {
        return Some((span / interval) as usize + 1);
    }

    // Some writers don't set steps.
    let dt = f64::from(second.time) - f64::from(first.time);
    let n = (f64::from(last.time) - f64::from(first.time)) / dt;
    if dt > 0. && n >= 0. && (n - n.round()).abs() < 1e-3 {
        return Some(n.round() as usize + 1);
    }

    None
}

/// Read frames from an XTC file, filtered by a [`FrameSlice`].
///
/// For index slices with a constant save interval, frames are identified by step, and we search
/// for each one instead of walking every header before it.
pub fn read_xtc(path: &Path, slice: FrameSlice) -> io::Result<Vec<DcdFrame>> {
    let mut r = BufReader::new(File::open(path)?);

    if let FrameSlice::Index { start, end, step } = slice
        && let Some(frames) = read_xtc_seeking(&mut r, start, end, step)?
    {
        return Ok(frames);
    }

    // Steps don't fit a constant interval, or this is a time slice: walk every header.
    r.seek(SeekFrom::Start(0))?;

    let mut result = Vec::new();
    let mut i = 0;
    while let Some(h) = XtcHeader::read(&mut r)? {
        if slice.past_end(i) {
            break;
        }

        let in_range = slice.contains(i, h.time.into());
        i += 1;
        if !in_range {
            r.seek_relative(h.data_size() as i64)?;
            continue;
        }

        result.push(h.read_frame(&mut r)?);
    }

    Ok(result)
}

/// `None` if steps don't fit a constant interval.
fn read_xtc_seeking(
    r: &mut BufReader<File>,
    start: Option<usize>,
    end: Option<usize>,
    step: usize,
) -> io::Result<Option<Vec<DcdFrame>>> {
    let Some(mut seeker) = XtcSeeker::new(r)? else {
        return Ok(None);
    };

    let end = end.map_or(seeker.num_frames, |e| (e + 1).min(seeker.num_frames));
    let mut frames = Vec::new();

    for i in (start.unwrap_or(0)..end).step_by(step.max(1)) {
        // Missing from the file, e.g. from a gap in steps.
        if i < seeker.next.0 {
            continue;
        }

        let Some((off, h, idx)) = seeker.find(i)? else {
            return Ok(None);
        };

        if idx == i {
            frames.push(seeker.read_frame(off, &h, idx)?);
        } else {
            seeker.next = (idx, off);
        }
    }

    Ok(Some(frames))
}

/// Bounds on bytes read per chunk when searching for a frame header.
const MIN_SCAN_CHUNK: u64 = 1 << 12;
const MAX_SCAN_CHUNK: u64 = 1 << 16;
/// The large format's header length; the longest.
const MAX_HEADER_LEN: u64 = 96;
/// Walk headers instead of searching when the target is at most this many frames, or about this
/// many bytes ahead.
const MAX_WALK: usize = 4;
const MAX_WALK_BYTES: u64 = 1 << 15;

/// Finds frames by index without walking every header before them. Frames are compressed and vary
/// in size, so we estimate a frame's offset from the average frame size, search forward for the
/// next header, and identify it by its step. This assumes a constant save interval.
struct XtcSeeker<'a> {
    r: &'a mut BufReader<File>,
    /// Tracked so we can use relative seeks, which keep the read buffer when possible.
    pos: u64,
    file_size: u64,
    natoms: usize,
    first_step: i64,
    interval: i64,
    num_frames: usize,
    /// A lower bound on the next unread frame's index, and its offset.
    next: (usize, u64),
}

impl<'a> XtcSeeker<'a> {
    /// `None` if steps don't fit a constant interval.
    fn new(r: &'a mut BufReader<File>) -> io::Result<Option<Self>> {
        let file_size = r.get_ref().metadata()?.len();

        let Some(first) = XtcHeader::read(r)? else {
            return Ok(None);
        };
        r.seek(SeekFrom::Start(first.frame_size() as u64))?;
        let Some(second) = XtcHeader::read(r)? else {
            return Ok(None);
        };
        let Some(last) = find_last_header(r, first.natoms, file_size)? else {
            return Ok(None);
        };

        let interval = i64::from(second.step) - i64::from(first.step);
        let span = i64::from(last.step) - i64::from(first.step);
        if interval <= 0 || span < 0 || span % interval != 0 {
            return Ok(None);
        }

        r.seek(SeekFrom::Start(0))?;

        Ok(Some(Self {
            r,
            pos: 0,
            file_size,
            natoms: first.natoms,
            first_step: first.step.into(),
            interval,
            num_frames: (span / interval) as usize + 1,
            next: (0, 0),
        }))
    }

    /// Frame index, from the step. `None` if off the step grid, or out of range.
    fn index(&self, h: &XtcHeader) -> Option<usize> {
        let d = i64::from(h.step) - self.first_step;
        if h.natoms != self.natoms || d < 0 || d % self.interval != 0 {
            return None;
        }
        let i = (d / self.interval) as usize;

        (i < self.num_frames).then_some(i)
    }

    fn seek_to(&mut self, off: u64) -> io::Result<()> {
        self.r.seek_relative(off as i64 - self.pos as i64)?;
        self.pos = off;

        Ok(())
    }

    /// `None` if there isn't a header on the step grid at `off`.
    fn header_at(&mut self, off: u64) -> io::Result<Option<(XtcHeader, usize)>> {
        self.seek_to(off)?;

        let Ok(Some(h)) = XtcHeader::read(self.r) else {
            return Ok(None);
        };
        self.pos += h.len as u64;

        Ok(self.index(&h).map(|i| (h, i)))
    }

    /// The first header at or after `from`, and before `to`, with its offset. Reads `chunk` bytes
    /// at a time.
    fn scan(&mut self, from: u64, to: u64, chunk: u64) -> io::Result<Option<(u64, XtcHeader)>> {
        // Frames are 4-byte aligned.
        let mut start = from & !3;
        let mut buf = Vec::new();

        while start < to {
            self.seek_to(start)?;

            // Overlap chunks so we can parse headers that start near a chunk's end.
            buf.clear();
            (&mut *self.r)
                .take(chunk + MAX_HEADER_LEN)
                .read_to_end(&mut buf)?;
            self.pos += buf.len() as u64;

            let word = |i: usize| i32::from_be_bytes(buf[i..i + 4].try_into().unwrap());
            let end = (to - start).min(chunk) as usize;

            for off in (0..end.min(buf.len().saturating_sub(7))).step_by(4) {
                let magic = word(off);
                if (magic != XTC_MAGIC && magic != XTC_MAGIC_LARGE)
                    || word(off + 4) as usize != self.natoms
                {
                    continue;
                }

                if let Ok(Some(h)) = XtcHeader::read(&mut &buf[off..]) {
                    return Ok(Some((start + off as u64, h)));
                }
            }

            if buf.len() as u64 <= chunk {
                break;
            }
            start += chunk;
        }

        Ok(None)
    }

    /// The first header with index at least `i`, with its offset and index. It's above `i` if frame
    /// `i` is missing. `None` if headers don't fit the step grid. `i` must be in range, and at least
    /// `self.next.0`.
    fn find(&mut self, i: usize) -> io::Result<Option<(u64, XtcHeader, usize)>> {
        // Frame i starts after `lo`, which has index at most i. Headers from `hi` on have index
        // `hi_i` or more, which is above i.
        let (mut lo_i, mut lo_off) = self.next;
        let (mut hi_i, mut hi_off) = (self.num_frames, self.file_size);

        // Capped in case frame sizes vary wildly; walking from `lo` is always correct.
        for _ in 0..64 {
            let avg = (hi_off - lo_off) / (hi_i - lo_i) as u64;
            if i - lo_i <= MAX_WALK || (i - lo_i) as u64 * avg <= MAX_WALK_BYTES {
                break;
            }

            // Aim early, so we usually land a frame or two before frame i, then walk.
            let guess = (lo_off + (i - lo_i) as u64 * avg).saturating_sub(2 * avg);
            if guess <= lo_off {
                break;
            }

            let chunk = (4 * avg).clamp(MIN_SCAN_CHUNK, MAX_SCAN_CHUNK);
            let Some((off, h)) = self.scan(guess, hi_off, chunk)? else {
                hi_off = guess;
                continue;
            };
            let Some(idx) = self.index(&h).filter(|&idx| idx > lo_i && idx < hi_i) else {
                return Ok(None);
            };

            if idx <= i {
                (lo_i, lo_off) = (idx, off);
            } else {
                (hi_i, hi_off) = (idx, off);
            }
        }

        let mut off = lo_off;
        loop {
            let Some((h, idx)) = self.header_at(off)? else {
                return Ok(None);
            };
            if idx < lo_i {
                return Ok(None);
            }
            if idx >= i {
                return Ok(Some((off, h, idx)));
            }

            lo_i = idx + 1;
            off += h.frame_size() as u64;
        }
    }

    /// Reads the frame whose header `find` just returned.
    fn read_frame(&mut self, off: u64, h: &XtcHeader, idx: usize) -> io::Result<DcdFrame> {
        self.seek_to(off + h.len as u64)?;

        let frame = h.read_frame(self.r)?;
        self.pos += h.data_size() as u64;
        self.next = (idx + 1, self.pos);

        Ok(frame)
    }
}

/// Write (append) frames to an XTC file, with step 0. See [`write_xtc_with_steps`].
pub fn write_xtc(path: &Path, frames: &[DcdFrame]) -> io::Result<()> {
    write_xtc_with_steps(path, frames, &[])
}

/// Write (append) frames to an XTC file, with each frame's MD step. XTC frames are
/// self-contained, so appending is safe. Uses [`DEFAULT_PRECISION`], and an orthorhombic box from
/// each frame's unit cell.
pub fn write_xtc_with_steps(path: &Path, frames: &[DcdFrame], steps: &[i32]) -> io::Result<()> {
    if !steps.is_empty() && steps.len() != frames.len() {
        return Err(io::Error::new(
            ErrorKind::InvalidInput,
            "XTC frame step count mismatch",
        ));
    }

    let Some(n_atoms) = frames.first().map(|f| f.atom_posits.len()) else {
        return Ok(());
    };
    if n_atoms == 0 {
        return Ok(());
    }
    if frames.iter().any(|f| f.atom_posits.len() != n_atoms) {
        return Err(io::Error::new(
            ErrorKind::InvalidInput,
            "inconsistent atom counts across frames",
        ));
    }

    let mut w = BufWriter::new(OpenOptions::new().create(true).append(true).open(path)?);

    for (i, frame) in frames.iter().enumerate() {
        // Å → nm
        let coords: Vec<_> = frame
            .atom_posits
            .iter()
            .map(|p| [p.x / 10., p.y / 10., p.z / 10.])
            .collect();
        let extent = (frame.unit_cell.bounds_high - frame.unit_cell.bounds_low) / 10.;
        let cell = [[extent.x, 0., 0.], [0., extent.y, 0.], [0., 0., extent.z]];
        let step = steps.get(i).copied().unwrap_or_default();

        // fs → ps
        write_frame(&mut w, step, (frame.time / 1_000.) as f32, cell, &coords)?;
    }

    w.flush()
}

/// Positions and box are in nm; time is in ps.
fn write_frame(
    w: &mut impl Write,
    step: i32,
    time: f32,
    cell: [[f32; 3]; 3],
    coords: &[[f32; 3]],
) -> io::Result<()> {
    let natoms = coords.len();
    let large = natoms > XTC_1995_MAX_NATOMS;
    let magic = if large { XTC_MAGIC_LARGE } else { XTC_MAGIC };

    for v in [magic, natoms as i32, step] {
        w.write_all(&v.to_be_bytes())?;
    }
    w.write_all(&time.to_be_bytes())?;
    for v in cell.as_flattened() {
        w.write_all(&v.to_be_bytes())?;
    }
    w.write_all(&(natoms as i32).to_be_bytes())?;

    // Up to 9 atoms are stored uncompressed.
    if natoms <= 9 {
        for v in coords.as_flattened() {
            w.write_all(&v.to_be_bytes())?;
        }

        return Ok(());
    }

    let (params, data) = codec::compress(coords, DEFAULT_PRECISION)?;

    w.write_all(&params.precision.to_be_bytes())?;
    for v in params.minint.iter().chain(&params.maxint) {
        w.write_all(&v.to_be_bytes())?;
    }
    w.write_all(&params.smallidx.to_be_bytes())?;

    if large {
        w.write_all(&(data.len() as u64).to_be_bytes())?;
    } else {
        w.write_all(&(data.len() as i32).to_be_bytes())?;
    }
    w.write_all(&data)?;

    // XDR pads opaque data to 4 bytes.
    let padding = data.len().next_multiple_of(4) - data.len();
    w.write_all(&[0; 3][..padding])
}

fn xdr_i32(r: &mut impl Read) -> io::Result<i32> {
    let mut b = [0; 4];
    r.read_exact(&mut b)?;

    Ok(i32::from_be_bytes(b))
}

fn xdr_f32(r: &mut impl Read) -> io::Result<f32> {
    let mut b = [0; 4];
    r.read_exact(&mut b)?;

    Ok(f32::from_be_bytes(b))
}
