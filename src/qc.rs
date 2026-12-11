//! Shared quantum chemistry input and output helpers.

use na_seq::Element;

/// Generates enums with a label, keyword, help text, and a list of variants for quantum chemistry keywords.
#[macro_export]
macro_rules! qc_keyword_enum {
    (
        $(#[$meta:meta])*
        $name:ident {
            $( $(#[$vmeta:meta])* $variant:ident => ($label:expr, $keyword:expr, $help:expr) ),+ $(,)?
        }
    ) => {
        $(#[$meta])*
        #[derive(
            Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize,
        )]
        pub enum $name {
            $( $(#[$vmeta])* $variant ),+
        }

        impl $name {
            #[allow(dead_code)]
            pub const ALL: &[Self] = &[$(Self::$variant),+];

            pub fn label(self) -> &'static str {
                match self { $(Self::$variant => $label),+ }
            }

            /// The program's keyword.
            #[allow(dead_code)]
            pub fn keyword(self) -> &'static str {
                match self { $(Self::$variant => $keyword),+ }
            }

            pub fn help(self) -> &'static str {
                match self { $(Self::$variant => $help),+ }
            }
        }
    };
}
/// A named program keyword.
#[derive(Clone, Copy, Debug)]
pub struct Choice {
    pub value: &'static str,
    pub label: &'static str,
    pub group: &'static str,
    pub help: &'static str,
}

/// `custom` when not blank; otherwise `chosen`.
pub fn overridden<'a>(chosen: &'a str, custom: &'a str) -> &'a str {
    match custom.trim() {
        "" => chosen,
        custom => custom,
    }
}

/// The electron count of a neutral molecule of these atoms. `None` if it includes an element we
/// don't know the atomic number of.
pub fn electron_count(elements: impl IntoIterator<Item = Element>) -> Option<i64> {
    use Element::*;

    elements
        .into_iter()
        .map(|element| {
            Some(match element {
                Hydrogen => 1,
                Boron => 5,
                Carbon => 6,
                Nitrogen => 7,
                Oxygen => 8,
                Fluorine => 9,
                Sodium => 11,
                Magnesium => 12,
                Aluminum => 13,
                Silicon => 14,
                Phosphorus => 15,
                Sulfur => 16,
                Chlorine => 17,
                Potassium => 19,
                Calcium => 20,
                Titanium => 22,
                Manganese => 25,
                Iron => 26,
                Cobalt => 27,
                Copper => 29,
                Zinc => 30,
                Selenium => 34,
                Bromine => 35,
                Rubidium => 37,
                Molybdenum => 42,
                Silver => 47,
                Indium => 49,
                Tin => 50,
                Tellurium => 52,
                Iodine => 53,
                Barium => 56,
                Tungsten => 74,
                Gold => 79,
                Mercury => 80,
                Lead => 82,
                Other => return None,
            })
        })
        .sum()
}

/// The highest-energy frame of a scan, with energies in hartree.
pub struct ScanPeak {
    pub step: usize,
    points: usize,
    energy: f64,
    first_energy: f64,
}

impl ScanPeak {
    pub fn from_energies(mut energies: impl Iterator<Item = f64>) -> Option<Self> {
        let first_energy = energies.next()?;
        let mut peak = Self {
            step: 1,
            points: 1,
            energy: first_energy,
            first_energy,
        };

        for energy in energies {
            peak.points += 1;
            if energy > peak.energy {
                peak.step = peak.points;
                peak.energy = energy;
            }
        }

        Some(peak)
    }

    pub fn details(&self, filename: &str, xyz: Option<String>) -> serde_json::Value {
        serde_json::json!({
            "step": self.step,
            "points": self.points,
            "energy_hartree": self.energy,
            "relative_to_first_hartree": self.energy - self.first_energy,
            "filename": filename,
            "xyz": xyz,
        })
    }
}
