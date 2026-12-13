use crate::qc_keyword_enum as keyword_enum;

keyword_enum! {
    /// The calculation ORCA runs.
    OrcaTask {
        #[default]
        SinglePoint => ("Single-point energy", "", "Energy and properties at this geometry."),
        Qmmm => ("QM/MM", "QMMM", "Treat selected atoms quantum mechanically in an electrostatically embedded MM environment."),
        Gradient => ("Energy and gradient", "EnGrad", "Energy and nuclear gradient at this geometry."),
        Optimize => ("Optimize geometry", "", "Minimize the energy with respect to atom positions."),
        OptFreq => ("Optimize, then frequencies", "", "Optimize, then compute vibrational frequencies to confirm a minimum, and thermochemistry."),
        TransitionState => ("Transition state search (OptTS NumFreq)", "OptTS", "Optimize to a first-order saddle point, starting from an exact Hessian, then compute frequencies. Start from a guess near the TS."),
        Irc => ("Intrinsic reaction coordinate (IRC)", "IRC", "Follow the downhill path from a transition state. Use its geometry and Hessian."),
        Scan => ("Relaxed surface scan", "", "Step up to 3 bonds, angles, or dihedrals, optimizing everything else at each point."),
        Frequencies => ("Vibrational frequencies", "", "Harmonic frequencies, IR intensities, and thermochemistry at this geometry. Use an optimized geometry."),
        Charges => ("Partial charges", "", "Atomic partial charges. MBIS is slow but accurate; suitable for force-field parameterization."),
        ExcitedStates => ("Excited states (TD-DFT)", "", "Vertical excitation energies and the UV/Vis absorption spectrum."),
        Nmr => ("NMR shieldings", "NMR", "NMR chemical shieldings, and spin–spin couplings where requested."),
        ConformerSearch => ("GOAT (global geom opt)", "GOAT", "Find low-energy geometries, or explore reaction products. Use a fast gradient method such as GFN2-xTB."),
        Dynamics => ("Molecular dynamics", "MD", "MD with this method's forces. With quantum methods, much slower than force-field MD, but bonds may form and break. With SURFF, the topology is fixed."),
        Neb => ("Reaction path (NEB)", "", "Nudged elastic band from the molecule (reactant) to a product with the same atoms, in the same order. Variants find the climbing image or the transition state."),
    }
}

impl OrcaTask {
    /// The task's section in the ORCA manual.
    pub const fn docs_url(self) -> &'static str {
        match self {
            Self::SinglePoint | Self::Gradient => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "essentials/basics.html#keywords"
            ),
            Self::Qmmm => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "multiscalesimulations/qmmm-general.html"
            ),
            Self::Optimize => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/optimizations.html"
            ),
            Self::OptFreq | Self::Frequencies => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/frequencies.html"
            ),
            Self::TransitionState => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/optimizations_TS.html"
            ),
            Self::Irc => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/irc.html"
            ),
            Self::Scan => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/optimizations_scans.html"
            ),
            Self::Charges => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "spectroscopyproperties/population.html"
            ),
            Self::ExcitedStates => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "spectroscopyproperties/tddft.html"
            ),
            Self::Nmr => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "spectroscopyproperties/nmr.html"
            ),
            Self::ConformerSearch => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/goat.html"
            ),
            Self::Dynamics => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "moleculardynamics/moldyn.html"
            ),
            Self::Neb => concat!(
                "https://www.faccts.de/docs/orca/7.0/manual/contents/",
                "structurereactivity/neb.html"
            ),
        }
    }

    /// Whether it optimizes the geometry, so takes the optimization settings.
    pub fn optimizes(self) -> bool {
        matches!(
            self,
            Self::Optimize
                | Self::OptFreq
                | Self::TransitionState
                | Self::Scan
                | Self::ConformerSearch
        )
    }
}
