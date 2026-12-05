//! Quantum chemistry data (orbital coefficients, etc) used by quantum chemistry software
//! including Psi4, ORCA, and PySCF.
//!
//! Coordinates and exponents use atomic units.

use std::{
    f64::consts::{PI, SQRT_2},
    io,
    path::Path,
};

/// Length of one bohr in angstroms.
pub const BOHR_TO_ANGSTROM: f64 = 0.529177210903;
/// Basis function values below this are treated as zero.
pub const SCREEN_EPS: f64 = 1e-10;
/// Components in the largest supported shell (Cartesian g).
const MAX_COMPONENTS: usize = 15;

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn real(s: &str) -> io::Result<f64> {
    s.replace(['D', 'd'], "e")
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| invalid("Invalid Molden number"))
}
fn index(s: &str) -> io::Result<usize> {
    s.parse::<usize>()
        .ok()
        .and_then(|x| x.checked_sub(1))
        .ok_or_else(|| invalid("Expected a one-based Molden index"))
}
/// Recognizes both the standard extension and ORCA's compound extension.
pub fn is_molden(path: &Path) -> bool {
    let name = path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    name.ends_with(".molden") || name.ends_with(".molden.input")
}

pub struct Atom {
    pub number: u8,
    pub name: String,
    /// Gaussian center in bohr.
    pub xyz: [f64; 3],
}
pub struct Orbital {
    /// Orbital energy in hartrees.
    pub energy: f64,
    pub occupation: f64,
    pub beta: bool,
    pub coefficients: Vec<f64>,
}
pub struct Wavefunction {
    pub atoms: Vec<Atom>,
    shells: Vec<Shell>,
    pub labels: Vec<String>,
    pub orbitals: Vec<Orbital>,
}
/// A field sampled from the exported molecular orbital occupations.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Field {
    ElectronDensity,
    SpinDensity,
    /// Zero-based index in the file's orbital order.
    Orbital(usize),
}

/// Prepared field for repeated evaluations using one scratch buffer per caller.
pub struct OrbitalField<'a> {
    wavefunction: &'a Wavefunction,
    orbitals: Vec<(f64, &'a Orbital)>,
    amplitude: bool,
}

impl<'a> OrbitalField<'a> {
    /// (Occupation weight, orbital) pairs summed by this field.
    pub fn orbitals(&self) -> &[(f64, &'a Orbital)] {
        &self.orbitals
    }

    /// True for a signed orbital amplitude; false for a weighted sum of squares.
    pub fn amplitude(&self) -> bool {
        self.amplitude
    }

    /// Prepare to evaluate every point of `grid`.
    pub fn on_grid(&self, grid: Grid) -> GridField<'a> {
        let w = self.wavefunction;
        let mut tables: [Vec<f64>; 3] = Default::default();
        let mut starts = Vec::with_capacity(w.shells.len());
        let (mut primitive, mut function) = (0, 0);
        for shell in &w.shells {
            starts.push((primitive, function));
            primitive += shell.primitives.len();
            function += shell.components.len();

            let center = w.atoms[shell.atom].xyz;
            for (axis, table) in tables.iter_mut().enumerate() {
                for &(a, _) in &shell.primitives {
                    table.extend((0..grid.dims[axis]).map(|i| {
                        let d = grid.coord(axis, i) - center[axis];
                        (-a * d * d).exp()
                    }));
                }
            }
        }

        let n = self.orbitals.len();
        let mut coefficients = vec![0.; function * n];
        for (o, (_, orbital)) in self.orbitals.iter().enumerate() {
            for (mu, c) in orbital.coefficients.iter().enumerate() {
                coefficients[mu * n + o] = *c;
            }
        }

        GridField {
            wavefunction: w,
            grid,
            tables,
            starts,
            coefficients,
            weights: self.orbitals.iter().map(|(weight, _)| *weight).collect(),
            amplitude: self.amplitude,
        }
    }

    /// Evaluate at Cartesian coordinates in bohr. Densities are in electrons per cubic bohr.
    pub fn value_at(&self, point: [f64; 3], scratch: &mut Vec<f64>) -> f64 {
        self.wavefunction.basis_at(point, scratch);
        self.orbitals
            .iter()
            .map(|(weight, orbital)| {
                let value: f64 = orbital
                    .coefficients
                    .iter()
                    .zip(scratch.iter())
                    .map(|(c, b)| c * b)
                    .sum();
                if self.amplitude {
                    value
                } else {
                    weight * value * value
                }
            })
            .sum()
    }
}

/// A contracted Gaussian shell.
pub struct Shell {
    pub atom: usize,
    pub l: usize,
    pub pure: bool,
    /// (Exponent, coefficient) pairs. Coefficients include normalization.
    pub primitives: Vec<(f64, f64)>,
    /// In orbital coefficient order.
    pub components: Vec<Component>,
    /// Squared distance in bohr² beyond which every component is below `SCREEN_EPS`.
    pub cutoff_r2: f64,
}

pub struct Component {
    /// Cartesian powers; unused for pure shells.
    pub powers: [i32; 3],
    pub factor: f64,
}

impl Shell {
    fn radial(&self, r2: f64) -> f64 {
        self.primitives
            .iter()
            .map(|&(a, c)| c * (-a * r2).exp())
            .sum()
    }

    /// Angular part of each component at offset `d` from the center, where `r2 = |d|²`.
    fn angular(&self, [x, y, z]: [f64; 3], r2: f64, out: &mut [f64; MAX_COMPONENTS]) {
        if !self.pure {
            for (o, c) in out.iter_mut().zip(&self.components) {
                let [a, b, d] = c.powers;
                *o = c.factor * x.powi(a) * y.powi(b) * z.powi(d);
            }
            return;
        }

        // Regular solid harmonics r^l P_l^m(z/r) exp(i m phi), without the Condon-Shortley phase.
        let mut re = 1.;
        let mut im = 0.;
        for m in 0..=self.l {
            let mut prev = 0.;
            let mut curr = 1.;
            for n in m + 1..=self.l {
                let next = ((2 * n - 1) as f64 * z * curr - (n + m - 1) as f64 * r2 * prev)
                    / (n - m) as f64;
                prev = curr;
                curr = next;
            }
            let i = if m == 0 { 0 } else { 2 * m - 1 };
            out[i] = curr * re * self.components[i].factor;
            if m > 0 {
                out[i + 1] = curr * im * self.components[i + 1].factor;
            }
            let k = (2 * m + 1) as f64;
            (re, im) = (k * (x * re - y * im), k * (y * re + x * im));
        }
    }
}

/// Squared radius beyond which every component stays below `SCREEN_EPS`.
fn cutoff_r2(l: usize, pure: bool, primitives: &[(f64, f64)], components: &[Component]) -> f64 {
    // |angular| <= bound · r^l. Normalized solid harmonics with our factors stay within √2.
    let bound = if pure {
        SQRT_2
    } else {
        components.iter().map(|c| c.factor.abs()).fold(0., f64::max)
    };
    let envelope = |r: f64| {
        let radial: f64 = primitives
            .iter()
            .map(|&(a, c)| c.abs() * (-a * r * r).exp())
            .sum();
        bound * r.powi(l as i32) * radial
    };

    // Every term decreases past the most diffuse primitive's peak, sqrt(l / 2a).
    let a_min = primitives.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
    let mut lo = (l as f64 / (2. * a_min)).sqrt();
    if envelope(lo) < SCREEN_EPS {
        return lo * lo;
    }

    let mut hi = lo.max(1.) * 2.;
    while envelope(hi) >= SCREEN_EPS {
        lo = hi;
        hi *= 2.;
    }
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if envelope(mid) >= SCREEN_EPS {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    hi * hi
}

/// A regular Cartesian grid in bohr. X varies fastest.
#[derive(Clone, Copy, Debug)]
pub struct Grid {
    pub origin: [f64; 3],
    pub step: [f64; 3],
    pub dims: [usize; 3],
}

impl Grid {
    fn coord(&self, axis: usize, i: usize) -> f64 {
        self.origin[axis] + self.step[axis] * i as f64
    }
}

/// A field prepared for one grid, evaluated an X row at a time. Gaussians factor along the axes,
/// so exponentials come from per-axis tables; shells beyond their cutoff are skipped per row.
pub struct GridField<'a> {
    wavefunction: &'a Wavefunction,
    grid: Grid,
    /// `exp(-a (u - c)²)` per primitive along each axis: `tables[axis][primitive * dims[axis] + i]`.
    tables: [Vec<f64>; 3],
    /// Per shell: its first primitive in `tables`, and first basis function.
    starts: Vec<(usize, usize)>,
    /// Orbital coefficients by basis function: `coefficients[mu * orbitals + o]`.
    coefficients: Vec<f64>,
    weights: Vec<f64>,
    amplitude: bool,
}

/// Reusable buffers for `GridField::row`; one per thread.
#[derive(Default)]
pub struct RowScratch {
    /// Unscreened basis functions in a block, column-major.
    basis: Vec<f64>,
    /// Coefficient rows of the functions in `basis`.
    coefficients: Vec<f64>,
    radial: Vec<f64>,
    orbitals: Vec<f64>,
}

/// Points per block along a row. Short blocks screen out more functions; long ones keep the
/// orbital matrix product efficient.
const BLOCK: usize = 48;

impl GridField<'_> {
    /// Evaluate X row `j + dims[1] * k` into `out`, which holds `dims[0]` values.
    pub fn row(&self, row: usize, scratch: &mut RowScratch, out: &mut [f64]) {
        let [nx, ny, nz] = self.grid.dims;
        assert!(row < ny * nz && out.len() == nx, "Row outside grid");

        out.fill(0.);
        if self.weights.is_empty() {
            return;
        }

        let (j, k) = (row % ny, row / ny);
        for (block, out) in out.chunks_mut(BLOCK).enumerate() {
            self.block(j, k, block * BLOCK, scratch, out);
        }
    }

    /// Evaluate `out.len()` points of row (j, k), from X index `start`.
    fn block(&self, j: usize, k: usize, start: usize, scratch: &mut RowScratch, out: &mut [f64]) {
        let Grid {
            origin,
            step,
            dims: [nx, ny, nz],
        } = self.grid;
        let w = self.wavefunction;
        let n = self.weights.len();
        let len = out.len();
        let end = start + len - 1;
        let (y, z) = (self.grid.coord(1, j), self.grid.coord(2, k));
        let mut angular = [0.; MAX_COMPONENTS];
        scratch.basis.clear();
        scratch.coefficients.clear();
        scratch.radial.resize(len, 0.);

        for (shell, &(primitive, function)) in w.shells.iter().zip(&self.starts) {
            let center = w.atoms[shell.atom].xyz;
            let (dy, dz) = (y - center[1], z - center[2]);
            let d2 = dy * dy + dz * dz;
            if d2 > shell.cutoff_r2 {
                continue;
            }

            // The span of this block inside the cutoff sphere.
            let half = (shell.cutoff_r2 - d2).sqrt();
            let lo = ((center[0] - half - origin[0]) / step[0])
                .ceil()
                .max(start as f64);
            let hi = ((center[0] + half - origin[0]) / step[0])
                .floor()
                .min(end as f64);
            if lo > hi {
                continue;
            }

            let (lo, hi) = (lo as usize, hi as usize);

            let radial = &mut scratch.radial[lo - start..=hi - start];
            radial.fill(0.);
            for (p, &(_, c)) in shell.primitives.iter().enumerate() {
                let p = primitive + p;
                let weight = c * self.tables[1][p * ny + j] * self.tables[2][p * nz + k];
                if weight == 0. {
                    continue;
                }

                for (r, e) in radial
                    .iter_mut()
                    .zip(&self.tables[0][p * nx + lo..=p * nx + hi])
                {
                    *r += weight * e;
                }
            }

            let count = shell.components.len();
            let coefficients = &self.coefficients[function * n..(function + count) * n];
            let column = scratch.basis.len();
            if n > 1 {
                scratch.basis.resize(column + count * len, 0.);
                scratch.coefficients.extend_from_slice(coefficients);
            }
            for i in lo..=hi {
                let dx = self.grid.coord(0, i) - center[0];
                shell.angular([dx, dy, dz], dx * dx + d2, &mut angular);
                let r = scratch.radial[i - start];
                if n == 1 {
                    // One orbital: contract in place.
                    out[i - start] += r * angular[..count]
                        .iter()
                        .zip(coefficients)
                        .map(|(a, c)| a * c)
                        .sum::<f64>();
                } else {
                    for (m, a) in angular[..count].iter().enumerate() {
                        scratch.basis[column + m * len + i - start] = r * a;
                    }
                }
            }
        }

        if n == 1 {
            if !self.amplitude {
                for o in out.iter_mut() {
                    *o *= self.weights[0] * *o;
                }
            }
            return;
        }

        let functions = scratch.basis.len() / len;
        if functions == 0 {
            return;
        }

        scratch.orbitals.resize(len * n, 0.);
        // SAFETY: Each matrix's dimensions and strides lie within its buffer.
        unsafe {
            matrixmultiply::dgemm(
                len,
                functions,
                n,
                1.,
                scratch.basis.as_ptr(),
                1,
                len as isize,
                scratch.coefficients.as_ptr(),
                n as isize,
                1,
                0.,
                scratch.orbitals.as_mut_ptr(),
                n as isize,
                1,
            );
        }
        for (o, values) in out.iter_mut().zip(scratch.orbitals.chunks_exact(n)) {
            *o = if self.amplitude {
                values.iter().sum()
            } else {
                values
                    .iter()
                    .zip(&self.weights)
                    .map(|(v, w)| w * v * v)
                    .sum()
            };
        }
    }
}

const CARTESIAN: [&str; 5] = [
    "1",
    "x y z",
    "xx yy zz xy xz yz",
    "xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz",
    "xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz",
];

fn odd_factorial(l: usize) -> f64 {
    (1..=l).map(|k| (2 * k - 1) as f64).product()
}

fn factorial(n: usize) -> f64 {
    (1..=n).map(|k| k as f64).product()
}

impl Wavefunction {
    /// Load a Molden document from disk.
    pub fn load(path: &Path) -> io::Result<Self> {
        Self::parse(&std::fs::read_to_string(path)?)
    }

    /// Prepare the selected field once before evaluating points on a grid.
    pub fn field(&self, field: Field) -> io::Result<OrbitalField<'_>> {
        if let Field::Orbital(i) = field {
            let orbital = self
                .orbitals
                .get(i)
                .ok_or_else(|| invalid("Orbital index outside wavefunction"))?;
            return Ok(OrbitalField {
                wavefunction: self,
                orbitals: vec![(1., orbital)],
                amplitude: true,
            });
        }
        let separate_spins = self.orbitals.iter().any(|o| o.beta);
        if field == Field::SpinDensity
            && !separate_spins
            && self.orbitals.iter().any(|o| o.occupation.fract() != 0.)
        {
            return Err(invalid(
                "Spin density requires spin-resolved occupations for fractionally occupied orbitals.",
            ));
        }
        let orbitals = self
            .orbitals
            .iter()
            .filter_map(|o| {
                let weight = if field == Field::ElectronDensity {
                    o.occupation
                } else if separate_spins {
                    if o.beta { -o.occupation } else { o.occupation }
                } else if o.occupation == 1. {
                    1.
                } else {
                    0.
                };
                (weight != 0.).then_some((weight, o))
            })
            .collect();
        Ok(OrbitalField {
            wavefunction: self,
            orbitals,
            amplitude: false,
        })
    }

    /// Read real molecular orbitals and their Gaussian basis from a Molden document.
    pub fn parse(text: &str) -> io::Result<Self> {
        if text.trim().is_empty() {
            return Err(invalid("Empty Molden file"));
        }

        let mut section = String::new();
        let mut pure = [false; 6];
        let mut orca = false;
        let mut atoms = Vec::new();
        let mut gto = Vec::new();
        let mut mo = Vec::new();
        let mut scale = 1.;
        for line in text.lines().map(str::trim).filter(|s| !s.is_empty()) {
            if line.starts_with('[') {
                section = line.to_ascii_lowercase();
                if section.starts_with("[atoms]") {
                    scale = if section.contains("angs") {
                        1. / BOHR_TO_ANGSTROM
                    } else if section.contains("au") {
                        1.
                    } else {
                        return Err(invalid("Missing Molden atom units"));
                    };
                }
                if section == "[5d]" || section.contains("5d7f") {
                    pure[2] = true;
                    pure[3] = true;
                }
                if section.contains("5d10f") {
                    pure[2] = true;
                    pure[3] = false;
                }
                if section == "[7f]" {
                    pure[3] = true;
                }
                if section.contains("9g") {
                    pure[4] = true;
                    pure[5] = true;
                }
                if section == "[sto]" {
                    return Err(invalid("Slater basis functions are unsupported"));
                }
                if section == "[program] orca" {
                    orca = true;
                }
            } else if section.starts_with("[atoms]") {
                let row: Vec<_> = line.split_whitespace().collect();
                if row.len() != 6 || index(row[1])? != atoms.len() {
                    return Err(invalid("Invalid Molden atom row"));
                }
                atoms.push(Atom {
                    name: row[0].into(),
                    number: row[2]
                        .parse()
                        .map_err(|_| invalid("Invalid atomic number"))?,
                    xyz: [
                        real(row[3])? * scale,
                        real(row[4])? * scale,
                        real(row[5])? * scale,
                    ],
                });
            } else if section == "[gto]" {
                gto.push(line);
            } else if section == "[mo]" {
                mo.push(line);
            } else if (section == "[title]" && line.to_lowercase().contains("orca_2mkl"))
                || (section == "[program]" && line.eq_ignore_ascii_case("orca"))
            {
                orca = true;
            }
        }

        let mut result = Self {
            atoms,
            shells: Vec::new(),
            labels: Vec::new(),
            orbitals: Vec::new(),
        };

        let mut atom = usize::MAX;
        let mut rows = gto.into_iter();

        while let Some(line) = rows.next() {
            let row: Vec<_> = line.split_whitespace().collect();
            if row[0].parse::<usize>().is_ok() {
                atom = index(row[0])?;
                continue;
            }
            if atom >= result.atoms.len() || row.len() < 2 {
                return Err(invalid("Invalid Molden shell center"));
            }
            let name = row[0].to_ascii_lowercase();
            let ls = match name.as_str() {
                "sp" => vec![0, 1],
                _ => vec![
                    "spdfgh"
                        .find(&name)
                        .filter(|_| name.len() == 1)
                        .ok_or_else(|| invalid("Unsupported Molden shell"))?,
                ],
            };
            let count = row[1]
                .parse::<usize>()
                .ok()
                .filter(|&n| n > 0)
                .ok_or_else(|| invalid("Invalid primitive count"))?;
            if row.get(2).is_some_and(|s| real(s).ok() != Some(1.)) {
                return Err(invalid("Unsupported Molden shell scale"));
            }
            let mut contractions = vec![Vec::new(); ls.len()];
            for _ in 0..count {
                let mut primitive = rows
                    .next()
                    .ok_or_else(|| invalid("Incomplete GTO shell"))?
                    .split_whitespace();
                let a = real(primitive.next().unwrap_or(""))?;
                if a <= 0. {
                    return Err(invalid("Gaussian exponent must be positive"));
                }
                for c in &mut contractions {
                    c.push((a, real(primitive.next().unwrap_or(""))?));
                }
                if primitive.next().is_some() {
                    return Err(invalid("Unexpected primitive coefficient"));
                }
            }

            for (l, primitives) in ls.into_iter().zip(contractions) {
                result.add_shell(atom, l, pure[l], orca, primitives)?;
            }
        }

        if result.labels.is_empty() {
            return Err(invalid("No Gaussian basis in this file"));
        }

        result.orbitals = read_orbitals(mo, result.labels.len())?;
        Ok(result)
    }

    fn add_shell(
        &mut self,
        atom: usize,
        l: usize,
        pure: bool,
        orca: bool,
        mut primitives: Vec<(f64, f64)>,
    ) -> io::Result<()> {
        let mut components = Vec::new();
        let letter = ["s", "p", "d", "f", "g", "h"][l];
        let mut add = |label: String, powers, factor| {
            self.labels.push(format!(
                "{} {} · {}",
                atom + 1,
                self.atoms[atom].name,
                label
            ));
            components.push(Component { powers, factor });
        };

        if pure {
            for i in 0..=2 * l {
                let m = (i + 1) / 2;
                let sign = if orca && matches!(m, 3 | 4) { -1. } else { 1. };
                let factor = if m == 0 {
                    1.
                } else {
                    (2. * factorial(l - m) / factorial(l + m)).sqrt()
                };
                let signed = if i % 2 == 0 { -(m as i32) } else { m as i32 };
                add(format!("{letter}{signed:+}"), [0; 3], sign * factor);
            }
        } else {
            let order = CARTESIAN
                .get(l)
                .ok_or_else(|| invalid("Unsupported Cartesian angular momentum"))?;
            for name in order.split_whitespace() {
                let p = ['x', 'y', 'z'].map(|v| name.matches(v).count());
                let factor =
                    (odd_factorial(l) / p.map(odd_factorial).iter().product::<f64>()).sqrt();
                add(
                    if l == 0 {
                        "s".into()
                    } else {
                        format!("{letter}({name})")
                    },
                    p.map(|v| v as i32),
                    factor,
                );
            }
        }

        for (a, c) in &mut primitives {
            // Reference normalization is the Cartesian z^l primitive, also correct for C_l0.
            let norm =
                (2. * *a / PI).powf(0.75) * ((4. * *a).powi(l as i32) / odd_factorial(l)).sqrt();
            if orca {
                // orca_2mkl includes a primitive normalization in its contraction coefficients.
                let powers = match l {
                    0 => [0, 0, 0],
                    1 => [1, 0, 0],
                    2 => [1, 1, 0],
                    3 => [1, 1, 1],
                    4 => [2, 1, 1],
                    _ => [5, 0, 0],
                };
                if l >= 2 && !pure {
                    return Err(invalid("Unsupported ORCA Cartesian shell convention"));
                }
                *c *= (powers.map(odd_factorial).iter().product::<f64>() / odd_factorial(l)).sqrt();
            } else {
                *c *= norm;
            }
        }

        // Some exporters (including Psi4) write the original, unnormalized contractions.
        // Integrate the reference Cartesian component analytically; each angular component
        // has the same norm after the component factors above have been applied.
        let integral = PI.powf(1.5) * odd_factorial(l) / 2f64.powi(l as i32);
        let mut norm2 = 0.;
        for &(a, ca) in &primitives {
            for &(b, cb) in &primitives {
                norm2 += ca * cb * integral / (a + b).powf(l as f64 + 1.5);
            }
        }

        if !norm2.is_finite() || norm2 <= 0. {
            return Err(invalid("Invalid Gaussian contraction norm"));
        }

        let scale = norm2.sqrt().recip();
        for (_, c) in &mut primitives {
            *c *= scale;
        }

        let cutoff_r2 = cutoff_r2(l, pure, &primitives, &components);
        self.shells.push(Shell {
            atom,
            l,
            pure,
            primitives,
            components,
            cutoff_r2,
        });
        Ok(())
    }

    /// Shells in orbital coefficient order.
    pub fn shells(&self) -> &[Shell] {
        &self.shells
    }

    /// Evaluate the basis at a point in bohr, replacing the contents of the scratch
    /// buffer in the same order as the orbital coefficients.
    pub fn basis_at(&self, point: [f64; 3], values: &mut Vec<f64>) {
        values.clear();
        let mut angular = [0.; MAX_COMPONENTS];

        for shell in &self.shells {
            let count = shell.components.len();
            let center = self.atoms[shell.atom].xyz;
            let d: [f64; 3] = std::array::from_fn(|i| point[i] - center[i]);
            let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            if r2 > shell.cutoff_r2 {
                values.resize(values.len() + count, 0.);
                continue;
            }

            let radial = shell.radial(r2);
            shell.angular(d, r2, &mut angular);
            values.extend(angular[..count].iter().map(|a| radial * a));
        }
    }
}

fn read_orbitals(lines: Vec<&str>, size: usize) -> io::Result<Vec<Orbital>> {
    let mut orbitals = Vec::new();
    let mut energy = None;
    let mut occ = None;
    let mut beta = None;
    let mut entries = Vec::new();
    // A new metadata block closes the previous orbital, irrespective of metadata order.
    for line in lines.into_iter().chain(["End="]) {
        if let Some((key, value)) = line.split_once('=') {
            if !entries.is_empty() {
                let mut coefficients = vec![0.; size];
                for (i, c) in entries.drain(..) {
                    coefficients[i] = c;
                }
                orbitals.push(Orbital {
                    energy: energy
                        .take()
                        .ok_or_else(|| invalid("Missing orbital energy"))?,
                    occupation: occ
                        .take()
                        .ok_or_else(|| invalid("Missing orbital occupation"))?,
                    beta: beta.take().ok_or_else(|| invalid("Missing orbital spin"))?,
                    coefficients,
                });
            }

            match key.trim().to_lowercase().as_str() {
                "ene" => energy = Some(real(value.trim())?),
                "occup" => {
                    let n = real(value.trim())?;
                    if !(0. ..=2.).contains(&n) {
                        return Err(invalid("Invalid orbital occupation"));
                    }
                    occ = Some(n);
                }
                "spin" => {
                    beta = Some(match value.trim().to_lowercase().as_str() {
                        "alpha" => false,
                        "beta" => true,
                        _ => return Err(invalid("Unknown orbital spin")),
                    })
                }
                _ => {}
            }
        } else {
            let mut row = line.split_whitespace();
            let i = index(row.next().unwrap_or(""))?;
            if i >= size {
                return Err(invalid("Orbital coefficient index exceeds basis size"));
            }
            entries.push((i, real(row.next().unwrap_or(""))?));
            if row.next().is_some() {
                return Err(invalid("Unexpected orbital coefficient data"));
            }
        }
    }

    if orbitals.is_empty() {
        return Err(invalid("No molecular orbitals in file"));
    }

    Ok(orbitals)
}
