//! Reading results from ORCA's text output, and the files it writes beside it.

use std::{fs, path::Path, str::Lines, sync::LazyLock};

use lin_alg::f64::Vec3;
use na_seq::Element;
use regex::Regex;

/// Population analyses: their name, and the header of their charge table in ORCA's output.
pub const CHARGE_SCHEMES: [(&str, &str); 5] = [
    ("MBIS", "MBIS ANALYSIS"),
    ("CHELPG", "CHELPG Charges"),
    ("Hirshfeld", "HIRSHFELD ANALYSIS"),
    ("Mulliken", "MULLIKEN ATOMIC CHARGES"),
    ("Löwdin", "LOEWDIN ATOMIC CHARGES"),
];

/// Per-atom partial charges, in output order.
#[derive(Clone, Debug, PartialEq)]
pub struct AtomCharges {
    pub elements: Vec<String>,
    /// Elementary charge.
    pub values: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct VibrationalMode {
    /// ORCA's mode index; the first 5 or 6 are translations and rotations, and left out.
    pub mode: usize,
    pub frequency_cm1: f64,
    pub imaginary: bool,
    pub ir_intensity_km_mol: Option<f64>,
}

/// One image of an NEB path.
#[derive(Clone, Debug, PartialEq)]
pub struct NebImage {
    /// Its index, or `TS`.
    pub image: String,
    /// Along the path. Not reported by NEB-TS.
    pub distance_angstrom: Option<f64>,
    pub energy_hartree: f64,
    /// Relative to the first image.
    pub relative_kcal_mol: f64,
    /// E.g. `CI`, or empty.
    pub marker: String,
}

pub fn terminated_normally(text: &str) -> bool {
    text.contains("ORCA TERMINATED NORMALLY")
}

/// `(major, minor, patch)`, from `Program Version 7.0.0`.
pub fn version(text: &str) -> Option<(u32, u32, u32)> {
    text.lines().find_map(|line| {
        let version = line.trim_start().strip_prefix("Program Version ")?;
        let mut parts = version
            .split_whitespace()
            .next()?
            .split('.')
            .map(|part| part.parse::<u32>().ok());

        Some((
            parts.next()??,
            parts.next()??,
            parts.next().flatten().unwrap_or(0),
        ))
    })
}

/// ORCA's own explanation of a failure: the lines around its last error.
pub fn error_message(text: &str) -> Option<String> {
    let lines: Vec<&str> = text.lines().collect();
    let index = lines.iter().rposition(|line| {
        let line = line.to_ascii_uppercase();
        line.contains("ERROR") || line.contains("ABORTING") || line.contains("UNRECOGNIZED")
    })?;
    let start = index.saturating_sub(2);
    let end = (index + 4).min(lines.len());

    Some(
        lines[start..end]
            .iter()
            .map(|line| line.trim())
            .filter(|line| !line.is_empty())
            .collect::<Vec<_>>()
            .join("\n"),
    )
}

/// The first number on the last line containing `marker`, after the marker.
pub fn last_number_after(text: &str, marker: &str) -> Option<f64> {
    let line = text.lines().rev().find(|line| line.contains(marker))?;
    let rest = &line[line.find(marker)? + marker.len()..];

    rest.split_whitespace().find_map(|word| {
        word.trim_matches(|c: char| c == ':' || c == '=')
            .parse()
            .ok()
    })
}

/// The lines after the last line containing `header`.
pub fn last_section<'a>(text: &'a str, header: &str) -> Option<Lines<'a>> {
    let start = text.rfind(header)?;
    let mut lines = text[start..].lines();
    lines.next();

    Some(lines)
}

/// Eₕ.
pub fn final_energy(text: &str) -> Option<f64> {
    last_number_after(text, "FINAL SINGLE POINT ENERGY")
}

pub fn dipole_debye(text: &str) -> Option<f64> {
    last_number_after(text, "Magnitude (Debye)")
}

/// Eₕ. From frequency calculations.
pub fn gibbs_free_energy(text: &str) -> Option<f64> {
    last_number_after(text, "Final Gibbs free energy")
}

/// HOMO and LUMO energies in eV, from the last orbital energy table. For unrestricted runs, the
/// alpha orbitals.
pub fn frontier_orbitals(text: &str) -> Option<(f64, f64)> {
    let mut homo = None;

    for line in last_section(text, "ORBITAL ENERGIES")? {
        let words: Vec<&str> = line.split_whitespace().collect();
        let [index, occupation, _, ev, ..] = words.as_slice() else {
            if homo.is_some() {
                break;
            }
            continue;
        };
        let (Ok(_), Ok(occupation), Ok(ev)) = (
            index.parse::<usize>(),
            occupation.parse::<f64>(),
            ev.parse::<f64>(),
        ) else {
            continue;
        };

        if occupation > 0.5 {
            homo = Some(ev);
        } else if let Some(homo) = homo {
            return Some((homo, ev));
        }
    }

    None
}

/// Per-atom charges from a table like `0 O : -0.33` or `0 O -0.29 0.00`, in the last section
/// headed `header`. See [`CHARGE_SCHEMES`].
pub fn atom_charges(text: &str, header: &str) -> Option<AtomCharges> {
    let mut elements = Vec::new();
    let mut values = Vec::new();

    for (i, line) in last_section(text, header)?.enumerate() {
        let words: Vec<&str> = line.split_whitespace().filter(|w| *w != ":").collect();
        let row = match words.as_slice() {
            [index, element, value, ..] => index
                .parse::<usize>()
                .ok()
                .filter(|index| *index == values.len())
                .and_then(|_| {
                    let element = element.trim_end_matches(':');
                    element.chars().all(char::is_alphabetic).then_some(element)
                })
                .zip(value.parse::<f64>().ok()),
            _ => None,
        };

        match row {
            Some((element, value)) => {
                elements.push(element.to_owned());
                values.push(value);
            }
            None if !values.is_empty() || i > 30 => break,
            None => {}
        }
    }

    (!values.is_empty()).then_some(AtomCharges { elements, values })
}

/// Every population analysis in the output, by name.
pub fn all_charges(text: &str) -> Vec<(&'static str, AtomCharges)> {
    CHARGE_SCHEMES
        .iter()
        .filter_map(|&(scheme, header)| Some((scheme, atom_charges(text, header)?)))
        .collect()
}

/// Zero-based atom pairs and their Mayer bond order. `None` if the output has no Mayer table;
/// empty if it has one with no bonds above the threshold.
pub fn mayer_bond_orders(text: &str) -> Option<Vec<(usize, usize, f32)>> {
    static ENTRY: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"B\(\s*(\d+)\s*-\s*[A-Za-z]+\s*,\s*(\d+)\s*-\s*[A-Za-z]+\s*\)\s*:\s*(\S+)")
            .unwrap()
    });
    let lines = last_section(text, "Mayer bond orders larger than")?;

    let mut orders = Vec::new();
    for line in lines
        .map(str::trim)
        .skip_while(|line| line.is_empty())
        .take_while(|line| line.starts_with("B("))
    {
        orders.extend(ENTRY.captures_iter(line).filter_map(|row| {
            let a = row[1].parse().ok()?;
            let b = row[2].parse().ok()?;
            let value = row[3].parse::<f32>().ok()?;

            (a != b && value.is_finite()).then_some((a, b, value))
        }));
    }

    Some(orders)
}

/// Non-zero vibrational modes, with IR intensities where ORCA reports them.
pub fn vibrational_modes(text: &str) -> Option<Vec<VibrationalMode>> {
    let mut modes = Vec::new();
    let mut in_table = false;

    // A few header lines, then rows like `6:  1630.17 cm**-1`.
    for line in last_section(text, "VIBRATIONAL FREQUENCIES")?.take(1_000) {
        let row = line.split_once(':').and_then(|(index, rest)| {
            let index = index.trim().parse::<usize>().ok()?;
            let frequency = rest.split_whitespace().next()?.parse::<f64>().ok()?;

            Some((index, frequency, rest))
        });

        let Some((mode, frequency_cm1, rest)) = row else {
            if in_table {
                break;
            }
            continue;
        };
        in_table = true;

        if frequency_cm1.abs() > 1e-6 {
            modes.push(VibrationalMode {
                mode,
                frequency_cm1,
                imaginary: frequency_cm1 < 0. || rest.contains("imaginary"),
                ir_intensity_km_mol: None,
            });
        }
    }

    // `Mode freq eps Int …`, where Int is in km/mol.
    if let Some(lines) = last_section(text, "IR SPECTRUM") {
        for line in lines.take(modes.len() + 12) {
            let words: Vec<&str> = line.split_whitespace().collect();
            let [index, _, _, intensity, ..] = words.as_slice() else {
                continue;
            };
            let (Ok(index), Ok(intensity)) = (
                index.trim_end_matches(':').parse::<usize>(),
                intensity.parse::<f64>(),
            ) else {
                continue;
            };

            if let Some(mode) = modes.iter_mut().find(|mode| mode.mode == index) {
                mode.ir_intensity_km_mol = Some(intensity);
            }
        }
    }

    (!modes.is_empty()).then_some(modes)
}

/// The NEB path's images, from the last path summary.
pub fn neb_path(text: &str) -> Option<Vec<NebImage>> {
    let mut images = Vec::new();

    // A few header lines, then rows like `4  0.932  -14.40562  34.08  0.00057  0.00018 <= CI`.
    // NEB-TS's summary has no distance column, and adds a `TS` row.
    for line in last_section(text, "PATH SUMMARY")?.take(400) {
        let (values, marker) = match line.split_once("<=") {
            Some((values, marker)) => (values, marker.trim()),
            None => (line, ""),
        };
        let mut words = values.split_whitespace();
        let label = words.next().unwrap_or_default();
        let numbers: Option<Vec<f64>> = words.map(|word| word.parse().ok()).collect();

        let row = numbers.filter(|_| label == "TS" || label.parse::<u32>().is_ok());
        let (distance_angstrom, energy_hartree, relative_kcal_mol) = match row.as_deref() {
            Some(&[distance, energy, relative, _, _]) => (Some(distance), energy, relative),
            Some(&[energy, relative, _, _]) => (None, energy, relative),
            _ if images.is_empty() => continue,
            _ => break,
        };

        images.push(NebImage {
            image: label.to_owned(),
            distance_angstrom,
            energy_hartree,
            relative_kcal_mol,
            marker: marker.to_owned(),
        });
    }

    (!images.is_empty()).then_some(images)
}

/// A relaxed surface scan's points: each coordinate's value, then the energy in Eₕ. From
/// `<base>.relaxscanact.dat`, or the output's summary.
pub fn relaxed_scan(directory: &Path, base: &str, text: &str) -> Option<Vec<Vec<f64>>> {
    fs::read_to_string(directory.join(format!("{base}.relaxscanact.dat")))
        .ok()
        .and_then(|scan| scan_rows(scan.lines()))
        .or_else(|| {
            let (_, summary) = text.rsplit_once("RELAXED SURFACE SCAN RESULTS")?;
            let (_, table) =
                summary.split_once("The Calculated Surface using the 'Actual Energy'")?;

            let lines = table
                .trim_start()
                .lines()
                .take_while(|line| !line.trim().is_empty());

            scan_rows(lines)
        })
}

fn scan_rows<'a>(lines: impl Iterator<Item = &'a str>) -> Option<Vec<Vec<f64>>> {
    // Reject invalid rows so the numbering still matches ORCA's XYZ file names.
    let rows = lines
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|word| word.parse::<f64>().ok().filter(|value| value.is_finite()))
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let columns = rows.first()?.len();

    (columns >= 2 && rows.iter().all(|row| row.len() == columns)).then_some(rows)
}

/// The last `CARTESIAN COORDINATES (ANGSTROEM)` block, as element symbols and positions.
pub fn final_coordinates(text: &str) -> Option<Vec<(String, Vec3)>> {
    let rows: Vec<_> = last_section(text, "CARTESIAN COORDINATES (ANGSTROEM)")?
        .map(str::trim)
        .skip_while(|line| line.is_empty() || line.chars().all(|c| c == '-'))
        .map_while(|line| {
            let words: Vec<&str> = line.split_whitespace().collect();
            let [symbol, x, y, z] = words.as_slice() else {
                return None;
            };
            Element::from_letter(symbol).ok()?;
            let coord = |v: &str| v.parse::<f64>().ok().filter(|v| v.is_finite());

            Some((
                symbol.to_string(),
                Vec3::new(coord(x)?, coord(y)?, coord(z)?),
            ))
        })
        .collect();

    (!rows.is_empty()).then_some(rows)
}

/// An `orca_plot` script for the SCF electrostatic potential as a Gaussian cube, written to
/// `<base>.scfp.esp.cube`. Run as `orca_plot <base>.gbw -i` with this on stdin. Needs
/// `<base>.densities`, e.g. from the `KeepDens` keyword, and ORCA 6.1 or newer.
pub fn esp_cube_plot_script(base: &str, grid_points: u32) -> String {
    let n = grid_points;

    // SCF ESP, Cube format, grid dimensions, generate, and exit.
    format!("1\n43\n{base}.scfp\n5\n7\n4\n{n} {n} {n}\n11\n12\n")
}
