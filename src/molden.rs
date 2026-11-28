//! Real molecular orbitals in the Molden AO order. Coordinates and exponents use atomic units.
use std::{f64::consts::PI, io, path::Path};

/// Length of one bohr in angstroms.
pub const BOHR_TO_ANGSTROM: f64 = 0.529177210903;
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

impl OrbitalField<'_> {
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

struct Shell {
    atom: usize,
    l: usize,
    pure: bool,
    primitives: Vec<(f64, f64)>,
    components: Vec<Component>,
}
struct Component {
    powers: [i32; 3],
    factor: f64,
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
        self.shells.push(Shell {
            atom,
            l,
            pure,
            primitives,
            components,
        });
        Ok(())
    }

    /// Evaluate the basis at a point in bohr, replacing the contents of the scratch
    /// buffer in the same order as the orbital coefficients.
    pub fn basis_at(&self, point: [f64; 3], values: &mut Vec<f64>) {
        values.clear();
        for shell in &self.shells {
            let center = self.atoms[shell.atom].xyz;
            let [x, y, z] = std::array::from_fn(|i| point[i] - center[i]);
            let r2 = x * x + y * y + z * z;
            let radial: f64 = shell
                .primitives
                .iter()
                .map(|&(a, c)| c * (-a * r2).exp())
                .sum();
            if shell.pure {
                // Regular solid harmonics r^l P_l^m(z/r) exp(i m phi), without the Condon-Shortley phase.
                let mut re = 1.;
                let mut im = 0.;
                for m in 0..=shell.l {
                    let mut prev = 0.;
                    let mut curr = 1.;
                    for n in m + 1..=shell.l {
                        let next = ((2 * n - 1) as f64 * z * curr - (n + m - 1) as f64 * r2 * prev)
                            / (n - m) as f64;
                        prev = curr;
                        curr = next;
                    }
                    let i = if m == 0 { 0 } else { 2 * m - 1 };
                    values.push(radial * curr * re * shell.components[i].factor);
                    if m > 0 {
                        values.push(radial * curr * im * shell.components[i + 1].factor);
                    }
                    let k = (2 * m + 1) as f64;
                    (re, im) = (k * (x * re - y * im), k * (y * re + x * im));
                }
            } else {
                for c in &shell.components {
                    let [a, b, d] = c.powers;
                    values.push(radial * c.factor * x.powi(a) * y.powi(b) * z.powi(d));
                }
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contracted_gaussian_and_signed_spherical_d_match_pyscf() {
        let text = "[Molden Format]\n[Atoms] AU\nH 1 1 0 0 0\n[5D]\n[GTO]\n1 0\ns 2 1.00\n2 2\n0.5 1\nd 1 1.00\n0.8 1\n[MO]\nEne=-0.5\nOccup=1\nSpin=Alpha\n1 1\n";
        let w = Wavefunction::parse(text).unwrap();
        let mut actual = Vec::new();
        w.basis_at([0.3, -0.4, 0.5], &mut actual);
        // PySCF eval_gto("GTOval_sph") at this point, reordered into Molden order.
        let expected = [
            0.4322235000658667,
            0.09332739713198923,
            0.19397735228491594,
            -0.2586364697132213,
            -0.04526138219981373,
            -0.15518188182793274,
        ];
        assert_eq!(actual.len(), expected.len());
        for (a, b) in actual.iter().zip(expected) {
            assert!((a - b).abs() < 1e-12);
        }
        let point = [0.3, -0.4, 0.5];
        for (field, value) in [
            (Field::Orbital(0), expected[0]),
            (Field::ElectronDensity, expected[0].powi(2)),
            (Field::SpinDensity, expected[0].powi(2)),
        ] {
            assert!((w.field(field).unwrap().value_at(point, &mut actual) - value).abs() < 1e-12);
        }
    }
}
