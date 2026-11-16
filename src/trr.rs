//! GROMACS TRR trajectory reading and writing. See `gromacs/output.rs` for general
//! trajectory data.

use std::{
    fs::{File, OpenOptions},
    io,
    io::{BufReader, BufWriter, ErrorKind, Read, Seek, SeekFrom, Write},
    path::Path,
    time::Instant,
};

use lin_alg::f64::Vec3;

use crate::{FrameSlice, gromacs::GromacsFrame};

const TRR_MAGIC: i32 = 1993;

/// One frame's header.
#[derive(Clone, Copy)]
struct TrrHeader {
    /// Bytes of the ir, e, box, vir, pres, top, and sym blocks, which precede coordinates.
    pre_size: usize,
    x_size: usize,
    v_size: usize,
    f_size: usize,
    natoms: usize,
    step: i32,
    time: f64,
    double_prec: bool,
    /// Bytes from the frame start to its first data block.
    len: usize,
}

impl TrrHeader {
    /// `None` at end of file.
    fn read(r: &mut impl Read) -> io::Result<Option<Self>> {
        let magic = {
            let mut b = [0; 4];
            match r.read_exact(&mut b) {
                Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(None),
                other => other?,
            }
            i32::from_be_bytes(b)
        };
        if magic != TRR_MAGIC {
            return Err(io::Error::new(
                ErrorKind::InvalidData,
                format!("TRR bad magic: expected {TRR_MAGIC}, got {magic}"),
            ));
        }

        let version_len = read_trr_version(r)?;

        // Block sizes in bytes: ir, e, box, vir, pres, top, sym, x, v, f.
        let mut sizes = [0; 10];
        for size in &mut sizes {
            *size = trr_i32(r)? as usize;
        }
        let [ir, e, box_size, vir, pres, top, sym, x_size, v_size, f_size] = sizes;

        let natoms = trr_i32(r)? as usize;
        let step = trr_i32(r)?;
        let _nre = trr_i32(r)?;

        // Precision: bytes per coordinate component tells us f32 vs f64.
        // Fall back to box_size (9 reals for a 3×3 matrix) if x is absent.
        let double_prec = if x_size > 0 && natoms > 0 {
            x_size == natoms * 3 * 8
        } else if box_size > 0 {
            box_size == 9 * 8
        } else {
            false
        };

        // Time (ps) and lambda; same float width as coordinates.
        let time = if double_prec {
            trr_f64(r)?
        } else {
            trr_f32(r)? as f64
        };
        let real_size = if double_prec {
            trr_f64(r)?;
            8
        } else {
            trr_f32(r)?;
            4
        };

        Ok(Some(Self {
            pre_size: ir + e + box_size + vir + pres + top + sym,
            x_size,
            v_size,
            f_size,
            natoms,
            step,
            time,
            double_prec,
            len: 4 + version_len + 13 * 4 + 2 * real_size,
        }))
    }

    fn data_size(&self) -> usize {
        self.pre_size + self.x_size + self.v_size + self.f_size
    }

    fn frame_size(&self) -> usize {
        self.len + self.data_size()
    }

    /// `None` if the next bytes aren't a header for a frame of this size and atom count.
    fn read_matching(r: &mut impl Read, frame_size: u64, natoms: usize) -> Option<Self> {
        Self::read(r)
            .ok()
            .flatten()
            .filter(|h| h.frame_size() as u64 == frame_size && h.natoms == natoms)
    }
}

/// This isn't stored directly in the file. If all frames are the same size, we infer it from
/// the first, second, and last frame headers. Otherwise, we traverse all frame headers.
pub struct TrrMetadata {
    pub num_atoms: usize,
    pub num_frames: usize,
    pub start_step: f32,
    pub save_interval_steps: usize,
    pub dt: f32,
    pub end_time: f32,
    /// In the first frame.
    pub has_velocities: bool,
    /// In the first frame.
    pub has_forces: bool,
}

impl TrrMetadata {
    pub fn read(path: &Path) -> io::Result<Self> {
        let mut r = BufReader::new(File::open(path)?);
        let file_size = r.get_ref().metadata()?.len();

        let Some(first) = TrrHeader::read(&mut r)? else {
            return Ok(Self::from_headers(0, None, None, None));
        };

        if let Some(result) = Self::read_fixed_size(&mut r, &first, file_size)? {
            return Ok(result);
        }

        let start = Instant::now();
        println!("Frames vary in size; starting TRR frame scan to load metadata...");

        r.seek(SeekFrom::Start(first.frame_size() as u64))?;

        let mut num_frames = 1;
        let mut second = None;
        let mut last = first;
        while let Some(h) = TrrHeader::read(&mut r)? {
            if num_frames == 1 {
                second = Some(h);
            }
            last = h;
            num_frames += 1;

            r.seek_relative(h.data_size() as i64)?;
        }

        let elapsed = start.elapsed().as_millis();
        println!("Scan complete in {elapsed} ms");

        Ok(Self::from_headers(
            num_frames,
            Some(&first),
            second.as_ref(),
            Some(&last),
        ))
    }

    /// `None` if frames don't all appear to be the first one's size.
    fn read_fixed_size(
        r: &mut BufReader<File>,
        first: &TrrHeader,
        file_size: u64,
    ) -> io::Result<Option<Self>> {
        let frame_size = first.frame_size() as u64;
        if file_size % frame_size != 0 {
            return Ok(None);
        }
        let num_frames = (file_size / frame_size) as usize;

        let mut header_at = |i: usize| -> io::Result<Option<TrrHeader>> {
            r.seek(SeekFrom::Start(i as u64 * frame_size))?;

            // Data where a header should be means frames vary in size.
            Ok(TrrHeader::read_matching(r, frame_size, first.natoms))
        };

        let second = if num_frames > 1 {
            let Some(h) = header_at(1)? else {
                return Ok(None);
            };
            Some(h)
        } else {
            None
        };
        let Some(last) = header_at(num_frames - 1)? else {
            return Ok(None);
        };

        Ok(Some(Self::from_headers(
            num_frames,
            Some(first),
            second.as_ref(),
            Some(&last),
        )))
    }

    fn from_headers(
        num_frames: usize,
        first: Option<&TrrHeader>,
        second: Option<&TrrHeader>,
        last: Option<&TrrHeader>,
    ) -> Self {
        let (dt, save_interval_steps) = match (first, second) {
            (Some(a), Some(b)) => (
                (b.time - a.time) as f32,
                (b.step - a.step).unsigned_abs() as usize,
            ),
            _ => (0., 0),
        };

        Self {
            num_atoms: first.map_or(0, |h| h.natoms),
            num_frames,
            start_step: first.map_or(0., |h| h.step as f32),
            save_interval_steps,
            dt,
            end_time: last.map_or(0., |h| h.time as f32),
            has_velocities: first.is_some_and(|h| h.v_size > 0),
            has_forces: first.is_some_and(|h| h.f_size > 0),
        }
    }
}

/// Parse a GROMACS `.trr` trajectory file into a sequence of [`GromacsFrame`]
/// values, filtered by a [`FrameSlice`].
///
/// The TRR format is XDR-encoded (big-endian). Each frame contains a header
/// with block sizes that determine both the atom count and the floating-point
/// precision (single vs double) used for that run. Coordinate, velocity, and force blocks
/// are decoded; box, virial, and pressure blocks are skipped.
///
/// Values are kept in GROMACS native units (nm).
///
/// [Format reference](https://manual.gromacs.org/current/reference-manual/file-formats.html#trr)
pub fn read_trr(trr: &Path, slice: FrameSlice) -> io::Result<Vec<GromacsFrame>> {
    let mut r = BufReader::new(File::open(trr)?);
    let file_size = r.get_ref().metadata()?.len();

    let Some(first) = TrrHeader::read(&mut r)? else {
        return Ok(Vec::new());
    };

    if let FrameSlice::Index { start, end, step } = slice
        && let Some(frames) = read_trr_fixed_size(&mut r, &first, file_size, start, end, step)?
    {
        return Ok(frames);
    }

    // Frames vary in size, or this is a time slice: walk every header.
    r.seek(SeekFrom::Start(0))?;

    let mut frames = Vec::new();
    let mut frame_idx = 0;
    while let Some(h) = TrrHeader::read(&mut r)? {
        if slice.past_end(frame_idx) {
            break;
        }

        let in_range = slice.contains(frame_idx, h.time);
        frame_idx += 1;
        if !in_range {
            r.seek_relative(h.data_size() as i64)?;
            continue;
        }

        frames.push(read_trr_frame(&mut r, &h)?);
    }

    Ok(frames)
}

/// If all frames are the first one's size, seek directly to each frame in the slice, instead of
/// walking every header up to its end. `None` if frames vary in size. `r` must be just past the
/// first header.
fn read_trr_fixed_size(
    r: &mut BufReader<File>,
    first: &TrrHeader,
    file_size: u64,
    start: Option<usize>,
    end: Option<usize>,
    step: usize,
) -> io::Result<Option<Vec<GromacsFrame>>> {
    let frame_size = first.frame_size() as u64;
    if file_size % frame_size != 0 {
        return Ok(None);
    }
    let num_frames = (file_size / frame_size) as usize;

    let start = start.unwrap_or(0);
    let end = end.map_or(num_frames, |e| (e + 1).min(num_frames));

    // Tracked so we can use relative seeks, which keep the read buffer when possible.
    let mut pos = first.len as u64;
    let mut frames = Vec::new();

    for i in (start..end).step_by(step.max(1)) {
        let frame_start = i as u64 * frame_size;
        r.seek_relative(frame_start as i64 - pos as i64)?;

        let Some(h) = TrrHeader::read_matching(r, frame_size, first.natoms) else {
            return Ok(None);
        };
        frames.push(read_trr_frame(r, &h)?);

        pos = frame_start + frame_size;
    }

    Ok(Some(frames))
}

/// Reads one frame's data. `r` must be just past its header.
fn read_trr_frame(r: &mut BufReader<File>, h: &TrrHeader) -> io::Result<GromacsFrame> {
    fn read_vecs(
        r: &mut impl Read,
        size: usize,
        natoms: usize,
        double_prec: bool,
    ) -> io::Result<Vec<Vec3>> {
        if size == 0 {
            return Ok(Vec::new());
        }

        let mut result = Vec::with_capacity(natoms);
        for _ in 0..natoms {
            let (x, y, z) = if double_prec {
                (trr_f64(r)?, trr_f64(r)?, trr_f64(r)?)
            } else {
                (trr_f32(r)? as f64, trr_f32(r)? as f64, trr_f32(r)? as f64)
            };
            result.push(Vec3 { x, y, z });
        }

        Ok(result)
    }

    r.seek_relative(h.pre_size as i64)?;

    // Positions in nm, velocities in nm/ps, and forces in kJ/(mol·nm).
    let atom_posits = read_vecs(r, h.x_size, h.natoms, h.double_prec)?;
    let atom_velocities = read_vecs(r, h.v_size, h.natoms, h.double_prec)?;
    let atom_forces = read_vecs(r, h.f_size, h.natoms, h.double_prec)?;

    Ok(GromacsFrame {
        time: h.time,
        atom_posits,
        atom_velocities,
        atom_forces,
        energy: None,
    })
}

/// Write frames to a TRR file, appending if it already exists.
///
/// TRR frames are self-contained, so appending is the canonical way to build
/// up a trajectory incrementally — `gmx traj`, `gmx trjcat`, VMD, and MDAnalysis
/// all read frames sequentially until EOF, with no file-level header to maintain.
///
/// Coordinates are written in GROMACS native units (nm: not Å!).
/// Velocities are written as-is (nm/ps). Both use single-precision (`f32`),
/// which is the GROMACS default. Frames with no velocity data (`atom_velocities`
/// empty or length-mismatched) omit the velocity block (`v_size = 0`).
pub fn write_trr(path: &Path, frames: &[GromacsFrame]) -> io::Result<()> {
    write_trr_with_metadata(path, frames, &[])
}

/// Write frames with optional step numbers and orthorhombic box lengths in nm.
pub fn write_trr_with_metadata(
    path: &Path,
    frames: &[GromacsFrame],
    metadata: &[(i32, Option<[f32; 3]>)],
) -> io::Result<()> {
    if !metadata.is_empty() && metadata.len() != frames.len() {
        return Err(io::Error::new(
            ErrorKind::InvalidInput,
            "TRR frame metadata length mismatch",
        ));
    }

    let mut w = BufWriter::new(OpenOptions::new().create(true).append(true).open(path)?);

    for (i, frame) in frames.iter().enumerate() {
        let (step, cell) = metadata.get(i).copied().unwrap_or_default();
        let natoms = frame.atom_posits.len();
        let has_vel = frame.atom_velocities.len() == natoms && natoms > 0;
        let has_forces = frame.atom_forces.len() == natoms && natoms > 0;

        let x_size = (natoms * 3 * 4) as i32;
        let v_size = if has_vel { (natoms * 3 * 4) as i32 } else { 0 };
        let f_size = if has_forces {
            (natoms * 3 * 4) as i32
        } else {
            0
        };

        // Magic, C-string buffer length, then the XDR version string.
        w.write_all(&1993_i32.to_be_bytes())?;
        w.write_all(&13_u32.to_be_bytes())?;
        w.write_all(&12_u32.to_be_bytes())?;
        w.write_all(b"GMX_trn_file")?;

        // Header: ir, e, box, vir, pres, top, sym, x, v, f, natoms, step, nre.
        for val in [
            0i32,
            0,
            if cell.is_some() { 36 } else { 0 },
            0,
            0,
            0,
            0,
            x_size,
            v_size,
            f_size,
            natoms as i32,
            step,
            0,
        ] {
            w.write_all(&val.to_be_bytes())?;
        }

        // Time (ps) and lambda — single precision, no lambda in our data.
        w.write_all(&(frame.time as f32).to_be_bytes())?;
        w.write_all(&0_f32.to_be_bytes())?;

        if let Some([a, b, c]) = cell {
            for component in [a, 0., 0., 0., b, 0., 0., 0., c] {
                w.write_all(&component.to_be_bytes())?;
            }
        }

        // These stay in nm.
        for p in &frame.atom_posits {
            w.write_all(&(p.x as f32).to_be_bytes())?;
            w.write_all(&(p.y as f32).to_be_bytes())?;
            w.write_all(&(p.z as f32).to_be_bytes())?;
        }

        // Velocities: nm/ps, cast to f32.
        if has_vel {
            for v in &frame.atom_velocities {
                w.write_all(&(v.x as f32).to_be_bytes())?;
                w.write_all(&(v.y as f32).to_be_bytes())?;
                w.write_all(&(v.z as f32).to_be_bytes())?;
            }
        }

        // Forces: kJ/(mol·nm), cast to f32.
        if has_forces {
            for f in &frame.atom_forces {
                w.write_all(&(f.x as f32).to_be_bytes())?;
                w.write_all(&(f.y as f32).to_be_bytes())?;
                w.write_all(&(f.z as f32).to_be_bytes())?;
            }
        }
    }

    w.flush()
}

/// Returns bytes read.
fn read_trr_version(r: &mut impl Read) -> io::Result<usize> {
    // Older Bio Files output omitted the outer buffer length.
    let (length, prefix_len) = match trr_u32(r)? {
        13 => (trr_u32(r)?, 8),
        legacy => (legacy, 4),
    };
    let mut version = [0; 12];
    if length != 12 || {
        r.read_exact(&mut version)?;
        &version != b"GMX_trn_file"
    } {
        return Err(io::Error::new(
            ErrorKind::InvalidData,
            "Invalid TRR version string",
        ));
    }

    Ok(prefix_len + version.len())
}

fn trr_i32(r: &mut impl Read) -> io::Result<i32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(i32::from_be_bytes(b))
}

fn trr_u32(r: &mut impl Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_be_bytes(b))
}

fn trr_f32(r: &mut impl Read) -> io::Result<f32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(f32::from_be_bytes(b))
}

fn trr_f64(r: &mut impl Read) -> io::Result<f64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(f64::from_be_bytes(b))
}
