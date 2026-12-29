# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- **Citation:** the README, documentation, manual, and `CITATION.cff` cite the published paper, [https://doi.org/10.1021/acs.jcim.6c03857](https://doi.org/10.1021/acs.jcim.6c03857).

## [1.0.58] - 2026-12-28

### Fixed

- **Packmol hydration TIP3P template:** `MANIFEST.in` no longer `global-exclude`s every `*.pdb`, which had stripped `gatewizard/resources/water/TIP3P.pdb` from PyPI wheels (including 1.0.57). Visualize → Hydrate then failed with `TIP3P template not found` even when the API version was current. The water template is packaged again; resolver also checks `importlib.resources` and `sys.prefix` AmberTools paths.

### Changed

- **Update manifest:** `releases/gui-versions.json` advertises API **1.0.58** and GUI **1.0.17**. The desktop app requires this API.
- **User guide:** the command line opens structures, trajectories, saved views, and saved animations. Styles and the Skin representation are described with the other visualization controls.
- **User guide:** the Builder lipid picker names Amber and PACKMOL-Memgen parameter sources. The **Amber** column marks lipids whose parameters ship with the Amber lipid force field.
- **Documentation PDF:** the manual cover shows API **1.0.58** and GUI **1.0.17**.

## [1.0.57] - 2026-10-30

### Added

- **Maestro properties:** `list_maestro_entries`, `read_maestro_properties`, and `pick_headline_property` read Glide, MM/GBSA, IFD / Prime, and other CT-level scores from `.mae` / `.maegz` files (RDKit). The Visualize page uses the same module. Docs: `docs/api/maestro.md`.

### Fixed

- **Builder tleap:** `loadamberparams`, `loadoff`, and `loadPDB` paths in the system leap input are always quoted. Folders with spaces or hyphens no longer split into extra tleap tokens; plain paths keep working.
- **Engine discovery:** GROMACS candidates include the desktop GUI micromamba env and are sorted newest-first. `cpptraj` can be listed for Fix PBC the same way.

### Changed

- **Update manifest:** `releases/gui-versions.json` advertises API **1.0.57** and GUI **1.0.16**. The desktop app requires this API.
- **README:** MemPrO is listed with the other `[full]` packages. The install notes no longer call it out separately. The membrane-builder line points at the lipid catalog instead of repeating the counts. Install, dependencies, SSH cluster setup, and desktop install steps point at the documentation pages instead of duplicating them.
- **Docs:** Installation covers the desktop GUI installers (WSL, `.deb`, AppImage, macOS) and asks for at least 8 GB of free disk for the first-run environment. Under Linux / WSL, install steps (`.deb`, AppImage, Fedora) come before uninstall. The embedded GUI GROMACS is documented as `gromacs>=2023`. The user guide covers SSH identity files for cluster profiles and Fix PBC `gmx` / `cpptraj` picking. Troubleshooting covers display GPU and renderer memory overrides. Uninstallation documents `sudo apt remove` vs `sudo apt purge` for the Linux `.deb`.
- **User guide:** Visualize Open mentions Maestro files, the auto score order, and how to pick another property; it links to the Maestro properties API. Open also lists GRO, MOL2, SDF/SD, XYZ, TPR topologies, Amber restart coordinates with a topology, same-stem companions, **Coordinates only** (skip companion), and the multi-molecule SDF entry picker. Open → Trajectory… notes drag-to-reorder of multiple files. Tools → Fix PBC documents choosing a `gmx` or `cpptraj` executable when several are installed.

## [1.0.56] - 2026-10-25

### Added

- **User guide:** each app info button opens a full section. Preparation, Builder, Equilibration, Tools, and Analysis explain the choice and link to the API method that implements it. Equilibration documents compute target and the local CPU/GPU defaults separately from the cluster profile.
- **User guide:** Visualization and Animation describe the toolbar, representations, camera, sequence, structure checker, minimize, and the timeline tracks, capture, easing, and export.
- **Contributing:** `CONTRIBUTING.md` explains how to set up a development copy, run tests, and open a pull request. The README and docs index link to it.
- **Pull requests:** `.github/pull_request_template.md` asks for a summary, the related issue, and the test checklist.
- **Study cases:** STP10 (PDB 7AAQ) has a desktop walkthrough and an API walkthrough. Equilibration uses OpenMM. The API scripts and the cleaned protein are in `tests/study_cases/7aaq/`.
- **Study cases:** the 7AAQ scripts orient the protein with MemPrO before protonation, then build with the protein already oriented. The desktop walkthrough follows that order and includes a titration figure on the oriented PDB.
- **Roadmap:** `docs/roadmap.md` lists desktop features that are not built yet. The Tools page still marks concatenate/trim, extract frames, align trajectory, convert format, free energy, computational electrophysiology, and enhanced sampling as coming soon. Visualize still needs a way to strip extra molecules, and EVAPL stays experimental until it is checked against FATSLiM.

### Changed

- **Update manifest:** `releases/gui-versions.json` advertises API **1.0.56** and GUI **1.0.15**. The desktop app requires this API.
- **Build folder:** an existing build folder is reused only when overwrite is set. Otherwise generation refuses that name instead of writing a timestamped sibling. A name such as `02_build_name_2` copies ligand and peptide-cap parameters from `02_build_name` when that folder has them.
- **Salt concentration:** values above 2 M are accepted. Packmol-memgen `--saltcon` has no maximum; 0.15 M is only its default. A negative concentration is still rejected.
- **User guide:** Builder calls the launch button **Build system**. That step is not named preparation.
- **Equilibration ensembles:** NPAT is constant surface area. NPgT is constant surface tension. `surface_tension` applies to NPgT, not to NPAT.
- **Ligand parametrization:** `parametrize_ligand`, `parametrize_ligand_from_system_pdb`, and `parametrize_all_ligands` wait until antechamber exits. Pass `timeout` in seconds to stop antechamber on a timer. parmchk2 and tleap still stop after 120 seconds. Peptide caps use the same antechamber wait.
- **MemPrO:** `gatewizard[full]` installs CPU `mempro` ≥ 0.3.1. The 0.3 flags are unchanged. 0.3.1 fixes an Insane crash when a leaflet has fewer than 49 grid points.
- **Prepare-systems caps:** the protonation stage adds ACE and NME before PropKa unless the PDB already has a terminal cap. A saved protonation stage is reused until that result is deleted.
- **Quick reference:** the API quick reference is the start page. It shows how to activate the `gatewizard` environment and start Python, then carries PDB 6RV2 through the short-gap fill, protonation, membrane build, a short OpenMM tutorial run, and log reading. The tutorial sets Equilibration 6 and production to 1 ns and says the real stages are 47.625 ns and 50 ns. The README links to it.

### Fixed

- **Packmol hydration:** a small cavity with one water no longer hangs. AmberTools PACKMOL 21.0.1 stays in "Setting initial trial coordinates" when the solute is `fixed` and the box is only a few cells wide. The generated input sets `avoid_overlap no`, so that guess finishes and the solute stays fixed. A timeout writes `packmol.log` instead of crashing with `can't concat str to bytes`.
- **Structure checker:** `K+`, `Na+`, and `Cl-` are ions. Copies that sit near each other are not reported as alternate conformations, and the name is not an unknown residue. `diagnose_structure` accepts the topology that was used to open the coordinates.

### Security

- **Reporting:** vulnerabilities go to [gatewizard.project@gmail.com](mailto:gatewizard.project@gmail.com). The troubleshooting page uses that same address.

## [1.0.55] - 2026-10-20

### Changed

- **MemPrO:** `gatewizard[full]` installs the CPU package `mempro` ≥ 0.3.0. `MemPrO.run` accepts the 0.3.0 flags, including `-seed` and `-nc`, and leaves a flag off when it is the MemPrO default. `device="gpu"` is refused when JAX sees no GPU. The installation page gives the optional GPU extra separately for the API conda env and for the desktop app’s micromamba env. The prepare-systems script passes a fixed seed so each orientation repeats.
- **Update manifest:** `releases/gui-versions.json` advertises API **1.0.55** and MemPrO **0.3.0**. The desktop app requires this API.

## [1.0.54] - 2026-10-19

### Changed

- **Update manifest:** `releases/gui-versions.json` advertises GUI **1.0.14**, API **1.0.54**, and MemPrO **0.2.0**. The installed app reads that file, and also the `versions.json` asset on the latest GUI release, and uses whichever lists the newer app.
- **User guide:** Visualize documents the sequence bar, short-loop filling, the structure checker (including a ligand pose), minimization of the current selection, and biological assembly. Preparation documents the higher-occupancy alternate conformation. Builder documents GAFF or GAFF2 with ABCG2 or AM1-BCC. The ligand API default charge method is ABCG2.
- **Documentation PDF:** `python scripts/build_docs_pdf.py` writes the manual to `docs/manual/GateWizard-manual.pdf`. The cover uses the black GUI emblem and wordmark. The home page uses `splash-light.png`, the same splash with the white artwork turned black for a white page. The cover shows the API and GUI versions and links to both repositories and the online documentation. Every page is numbered, and the contents list shows those page numbers. The section list is the bookmark tree, so Edge and Chrome show the same order. The Home page license names the same people as the authors. A Contributors section lists the names in each repository's `contributors.yml` and the GitHub usernames from each repository, with profile links. The README links to the PDF. Snippet examples are included. The docs environment (`requirements-docs.txt`) and Edge or Chrome do the print.
- **AmberTools:** the conda environment pins AmberTools 26. `reduce` is installed from bioconda, because that AmberTools build does not ship it.
- **Alternate conformations:** `keep_most_likely_altlocs` and `apply_altloc_choices` treat a ligand, water, lipid, or other hetero group as its own residue. The identity is chain, residue number, insertion code, and residue name, so a ligand that reuses a protein number keeps its own letter. PDB `ATOM` and `HETATM` lines are the source of the altLoc column. The written file keeps those record types, plus SEQRES, LINK, and CONECT. A residue with no altLoc letter is still reported when its heavy atoms overlap, including two copies of one ligand in the same site. Ligand detection and extraction then keep a single pose.
- **Equilibration templates:** The shared templates version is v1 (17 Oct 2026).
- **Short gaps:** numbering gaps of 1 to 6 residues are filled with PDBFixer. The sequence comes from SEQRES, or from a sequence passed for that gap. Longer gaps are reported and left open. A sequence that is not a standard amino acid, such as HSK, stays open. The new atoms are inserted into a copy of the original PDB, and later atom serials move up. Ligands and the other records stay as they were. The prepare-systems script does this before orientation. A packed membrane whose serial is written on the record name, such as `HETATM10000`, is realigned before tleap. A hybrid-36 residue number such as `A00A` (residue 10010) is read and written back into Amber's four-digit field. A serial past 99999 written as hybrid-36 (`A0000`) or hexadecimal (`186A0`) is read as atom 100000.
- **Minimize selection:** a prepared residue that is short one hydrogen, such as THR without the hydroxyl hydrogen HG1, still minimizes. OpenMM adds that hydrogen only inside the calculation. The written PDB keeps every original atom and changes coordinates only for the atoms that were selected. Every other atom Amber can build stays fixed. Selected residues Amber cannot build are relaxed with a repulsive steric bump, then written in the same PDB. A mixed selection runs OpenMM first and the bump second. `tolerance` sets the convergence in kJ/mol/nm, and `max_rmsd` caps how far those atoms move. Potassium and the other Amber monoatomic ions (sodium, chloride, magnesium, calcium, zinc, and the same small set) can be minimized too. A prepared structure keeps its hydrogens. The desktop app stores each run as a new PDB in a `minimized` folder next to the structure.
- **Lipid list:** the membrane builder accepts the packmol-memgen catalog from `--available_lipids_all` (version 2025.1.29). GateWizard supports 4028 atomistic lipids. 3770 of them are PACKMOL-Memgen Lipid_ext and are parametrized by sourcing `leaprc.lipid_ext` after lipid21 or lipid17. Those parameters are not in Amber's `lipid21.lib`. POPC and the other Amber lipids do not load that extension. A failed tleap fails the build. The catalog lists 4055 names; the 27 SIRAH lipids are coarse-grained and are not supported. `get_available_lipids()` returns the names, and `get_lipid_catalog()` returns the full records.
- **Prepare-systems script:** each finished stage and builder replica is written to `results/timings.csv` immediately. The summary keeps sub-second stages (a time under 0.05 s is no longer shown as 0.0). Each finished builder replica also records packmol, pdb4amber, and tleap from the files in that build directory. `python prepare_systems.py --report` rewrites the table from saved stages and does not start a build. Preparation follows the GUI Prepare button: disulfide cysteines are renamed to CYX, missing protein heavy atoms are filled, protein hydrogens are removed, then `pdb4amber --reduce` adds Amber hydrogens. Ligands and ions keep their hydrogens. Bacteriorhodopsin retinal (RET) is parametrized at charge +1. The builder strips protein hydrogens before packing so a reduce name such as `HCA` on GLH is not passed to tleap. Crystal ions keep the deposited residue and atom names; pdb4amber in the builder renames them, as in the GUI. The Visualize structure checker runs on the selected chains before preparation and again on `prepared.pdb`, and writes `structure_check_before/report.txt` and `structure_check_after/report.txt`. Findings do not stop the build. Photosystem II iron residue FE2 has its atom renamed from FE to FE2 so tleap uses the Amber ion template. Residue FE3 is written as Amber residue FE (the Fe3+ unit). CU1, GD3, IOD, NH4, U4+, HE+, and HZ+ take the atom name from the same ion library when the deposited atom does not match. `PROTOCOL` can run minimization, the membrane equilibration stages, and production after a build. It is off unless a system sets `protocol`. The SpoVM (2MVH) protocol dict is commented out, so that system is only prepared. Uncomment it to run minimization, Equilibration 1–6, and 1 ns of production with OpenMM. Stage lengths are edited with `stage_ns`.
- **API install docs:** the README and installation page now use one full environment: AmberTools 26, bioconda `reduce`, ParmEd 4.3.0, OpenMM, PDBFixer, `cudatoolkit`, CPU GROMACS, `gatewizard[full]`, and MemPrO `v0.2.0`. The core list also names gemmi, freud-analysis, requests, and Pillow. A checkout uses `environment.yml`, which already installs MemPrO.
- **MemPrO:** the orientation pin is GitHub release `v0.2.0`. `conda env create -f environment.yml` installs it. `pip install gatewizard[full]` still needs `pip install "mempro @ git+https://github.com/pstansfeld/MemPrO.git@v0.2.0"`, because PyPI cannot take a git dependency.
- **Ligand picture:** the Final drawing keeps the bonds from the parametrized mol2. A bond stored as type 3 is drawn as a triple bond only when the atoms are that close. A ring of shorter bonds is drawn aromatic, and a longer bond is drawn single, so a piperazine and an aromatic ring are not drawn with crossed triple bonds.
- **Ligand charges:** antechamber still defaults to GAFF2 with ABCG2. GAFF2 with AM1-BCC, and GAFF with ABCG2, still run, and the result includes a warning that Amber recommends GAFF with AM1-BCC or GAFF2 with ABCG2. A build that mixes GAFF and GAFF2 sources both leaprc files.
- **Prepare-systems ligands:** a system can set `atom_type` (`gaff2` or `gaff`) and `charge_method` (`abcg2` or `bcc`). The default remains GAFF2 with ABCG2. GAFF2 with AM1-BCC, and GAFF with ABCG2, still run and print Amber's pairing warning. A `parametrize` value can be the net charge, or a dict with `charge`, `atom_type`, and `charge_method` for that residue.
- **Prepare-systems assembly:** a system can set `assembly` (`id`, `waters`, `drop_overlaps`) and `assembly_from`. 3T4D builds biological assembly 2 from the more complete monomer, keeps the crystal waters, and drops symmetry copies that land on the same point. The expanded chains are renamed to one letter before MemPrO. A water named in `keep_hetero` stays through pdb4amber. The `SYSTEMS` list runs from the smallest packed system to the largest.
- **Prepare-systems page:** each system in `prepare_systems.py` now has the finished atom counts, the builder time, what the structure checker reported, and the choice to make before changing chains, ligands, waters, or MemPrO mode. Detergents, crystal lipids, experimental water, and photosystem cofactors stay in the build when they are biologically relevant.
- **Documentation site:** built with Zensical (`requirements-docs.txt`, `zensical build`) and still published to the `gh-pages` branch. The header search panel opens wide enough to show result titles. Image-authoring guides under `docs/images/` are no longer published. The footer drops the “Made with Zensical” credit and labels the GitHub links (API, GUI, and Discussions).
- **Area per lipid default:** `apl_method` defaults to **`fatslim`** (external archived FATSLiM CLI). Install via `scripts/install_fatslim_env.sh` and set `GATEWIZARD_FATSLIM`. Docs spell out that those scripts live in the **API GitHub checkout**, not in a GUI `/usr/bin` install or a plain `pip install gatewizard` ([`docs/analysis.md`](docs/analysis.md)). **EVAPL** remains available but is labeled experimental / not yet validated (no silent fallback when FATSLiM is missing). Parallelism: `fatslim_nthreads` / `fatslim_jobs` on `calculate_area_per_lipid` / `run_bilayer_analysis` (per-process `--nthreads` + frame-chunk begin/end). Prefer small nthreads with more jobs.
- **Area per lipid (`apl_method='lipyphilic'`):** calls official `lipyphilic.analysis.area_per_lipid.AreaPerLipid` (no longer GateWizard’s freud empty-box path under that name). Non-empty `exclude_sel` requires lipyphilic with PR #164 (`pip install -r requirements-lipyphilic-git.txt`) or use `evapl`.
- **Area per lipid (`evapl` / `gridmat` / `vtmc`):** **EVAPL** uses one periodic XY Voronoi; exclude atoms whose Z lies in the **leaflet headgroup Z-range** are assigned to the nearest lipid and that cell is **successively clipped** by a half-plane vs each in-cell atom (no COM collapse). `apl_method='auto'` uses EVAPL when `exclude_sel` is set, else lipyphilic `AreaPerLipid`. **`gridmat`** (GW experimental) adds a GridMAT-MD-style grid assignment reference ([Allen et al. 2009](https://github.com/jalemkul/gridmat-md)); tune with `gridmat_n` / `gridmat_precision`. **`vtmc`** (GW experimental) adds Mori–Ogushi–Sugita Voronoi + Monte Carlo ([doi:10.1002/jcc.21973](https://doi.org/10.1002/jcc.21973)); tune with `vtmc_n_samples` / `vtmc_protein_radius`. Pure bilayers (`exclude_sel` empty) match lipyphilic (~Lx·Ly/n_leaflet). Dependency: `freud-analysis>=2.5.0`.
- **Equilibration (OpenMM):** keep CutoffPeriodic 9 Å + LRC (aligned with Amber/NAMD/GROMACS). `omm_readinputs.py` defaults match that (no Force-switch 1.2 nm trap). Equilibration membrane barostat uses `p_freq=15`; production keeps `p_freq=100`. Mini is folded into Eq1 (**NVT, fixed box → GPU**); **all** eq/production stages default to **CPU×1 + GPU×1** (including first packing Eq3). Run scripts set `--platform` per stage. Amber still forces first packing to CPU.
- **Equilibration resources (Amber / OpenMM):** Amber minimization and first packing barostat use **CPU×1**; OpenMM keeps GPU on Eq1 (mini folded in) and on first packing. Later MD stages stay on GPU for both engines.
- **Secondary structure (auto):** short peptides / D-aa / formyl-capped polymers prefer PDB HELIX/SHEET records before PSIQUE (better mid-chain coverage for entries like gramicidin).
- **PlotSpec grid:** `last_row_align` accepts **`end`** (right-align a short last row) in addition to `start` / `center`.
- **Analysis module layout:** engine-agnostic trajectory / structural analysis (`TrajectoryAnalyzer`, `run_structural_analysis`, helpers) moved from `gatewizard.utils.namd_analysis` to `gatewizard.utils.trajectory_analysis`. NAMD log / ENERGY / equilibration progress remain in `namd_analysis`. Bilayer analysis stays in `lipid_bilayer_analysis`.
- **Equilibration default protocol:** Eq6 packing extended from 17.625 ns to **47.625 ns** so Eq1–6 total **50 ns** of MD (was 20 ns). Same for GUI `base.json` and API `_build_universal_membrane_stages()` for all engines/ensembles.
- **Equilibration Eq1 label:** renamed from “heat/heating” to **thermalization** (velocities at target T; no temperature ramp).
- **Cluster probe:** collect Slurm partitions/nodes (`sinfo`) before the slower `module avail`, and batch path env queries into one SSH round-trip, so Run-on-cluster Resources can fill sooner.
- **Equilibration (testing):** experimental membrane schedule — thermalize/scaffold NVT, pack NPgT (γ=0), then production in the selected ensemble. Templates are `equilibration/{engine}/eq/` plus `production/{NVT,NPT,NPAT,NPgT}/`. Details in `equilibration/PROTOCOL.md`.
- **Equilibration defaults:** `get_default_stage_params` for Amber/NAMD/GROMACS/OpenMM now return the universal schedule; generators load `eq/` for mini+Eq1–6 and `production/{ensemble}` for production. Headers stamp the **stage** ensemble.
- **Equilibration pressure / surface tension:** OpenMM (`p_ref` / `p_tens`) and GROMACS (`ref_p`) now take stage `pressure` and `surface_tension` (dyn/cm; GROMACS NPgT converts γ→bar·nm ×10). Defaults remain 1 bar / 0 dyn/cm for packing.
- **Equilibration (Amber):** `ntwx` is substituted from stage `dcd_freq` (Eq6 / production 50000); `ioutfm=1` (NetCDF).
- **PlotSpec overlay:** shared y-label when all panels use the same one (structural Pub PNG keeps “RMSD (Å)” instead of “Multiple Properties”). Markers only on short overlay series.
- **PlotSpec grid:** panels may list `series_keys` to draw multiple sets on one subplot (energetic compare-by-property / by-set Pub PNG).
- **Publication plot export:** matplotlib uses the headless Agg backend in API/GUI export so Tk/Tcl is not touched from FastAPI worker threads (fixes `main thread is not in main loop` / `Tcl_AsyncDelete` log noise on WSL).

### Fixed

- **Minimize selection:** a water or another unrecognized molecule keeps its bond lengths and bond angles. HOH hydrogens sit near 1.18 Å, just past a strict covalent cutoff, so the O-H pair was missed and the angle was free to open.
- **Large membrane parametrization:** after packmol-memgen, a PDB whose residue numbers or atom serials no longer fit the PDB columns is rewritten before `pdb4amber`. Residue numbers stay at 9998, a spilled serial such as `272291Cl-` stays chloride, and CONECT records are dropped because a wrapped serial bonds the wrong atom. Disulfide SG pairs are added with `bond system.<resid>.SG`, using a residue number tleap has not already used. `loadPDB` does not copy CRYST1, so the leap input sets the box from that record. `system.pdb` is rewritten again after `savePDB` when tleap shifts the columns, and the box is kept, so restraint selections can read it.
- **Save one trajectory frame:** `write_current_frame_pdb` writes the universe's current timestep as a single-model PDB. A multi-model PDB or a DCD/XTC is not copied whole.
- **Preparation reduce log:** `pdb4amber --reduce` writes `reduce_info.log` next to the prepared PDB. It no longer appears in the directory where Python was started.
- **MemPro apply mismatch message:** when protein atoms cannot be matched, the error names the target structure file and the MemPro oriented PDB, and says to apply to the same structure used for the run.
- **Preparation ASH/GLH protons:** `complete_missing_heavy_atoms` / GUI Prepare now run tleap **after** Amber protonation names (ASH, GLH, HIP, …). Completing on ASP and only renaming afterward left the extra carboxylic proton off — the names only mattered later at packmol-memgen parametrization.

### Added

- **Study case, prepare systems:** the study-cases page walks through [`tests/study_cases/prepare_systems.py`](https://github.com/maurobedoya/gatewizard/blob/main/tests/study_cases/prepare_systems.py), which orients, protonates, and builds POPC systems. The example list is 2MVH, 1AFO, 1M0L, 7AAQ, 6RV2, and 3WU2. Running one PDB keeps the timings already stored for the others.
- **Structure checker:** `diagnose_structure` reports missing heavy atoms, residue-number gaps, SEQRES residues without coordinates, backbone breaks, alternate conformations grouped by residue, and protein chains that differ by a substitution or by length. The most likely conformation is the highest occupancy. `apply_altloc_choices` writes a PDB that keeps that letter, or a letter you choose, and leaves the original file unchanged.
- **Biological assembly:** `list_assemblies` and `build_assembly` expand the oligomer or capsid from the operators already in a PDB or mmCIF file. Crystal waters are left out unless requested. A file that is already the biological unit is not duplicated. The result is mmCIF so each copy keeps a chain name such as A1 or A2. Hetatms that land on the same point (ions on a symmetry axis) are counted, and `drop_overlaps` keeps one of each.
- **Titration figure:** `build_titration_figure` (also `run_titration` / `titration_figure`) returns the same panels as the GUI. Residues can be left out of the pKa and fraction panels, and the curves can be chosen. Disulfide cysteines are omitted on their own; PropKa’s 99.99 on those bridges is a placeholder, not a titration pKa.
- **Titration figure PNG:** `render_titration_png` draws that figure. Font sizes can follow the on-screen panels, and axis line style, curve-axis padding, and the panel C legend border follow the same choices as the GUI.
- **PlotSpec custom legend:** an outside legend can sit at a chosen spot (`loc: "custom"`, `x` and `y` as percent from the top-left of the figure). Publication PNG and PDF use that position instead of only the top, bottom, left, or right strip.
- **Docs header repos:** the MkDocs header (and drawer) now list both GitHub repositories — API (`maurobedoya/gatewizard`) and GUI (`franciscoadasme/gatewizard-gui`) — with latest tag, stars, and forks. API is stacked above GUI so the version tag stays visible.
- **Docs brand:** header and favicon use the GateWizard emblem; the Home page has a teal banner with the splash lockup (`docs/images/splash.png`).
- **Preparation complete missing protein atoms:** `complete_missing_heavy_atoms` uses Amber `tleap` templates to add missing side-chain heavy atoms on residues that already exist (not missing loops). GUI Prepare then runs `pdb4amber --reduce` for Amber hydrogens when `reduce` is installed.
- **Preparation preserve residue numbers:** `PreparationManager.restore_original_residue_numbers` and `run_pdb4amber_with_cap_fix(..., preserve_residue_numbers=False)` rewrite Amber sequential ids back to the input (chain-aware remum; compose cap mapping so a 200/205 loop gap survives ACE/NME). New caps get N-terminus − 1 (residue **0** when the chain starts at 1) and C-terminus + 1. `parse_residue_mapping_by_chain` keeps per-chain ids.
- **FATSLiM APL bridge:** `gatewizard.utils.fatslim_apl` resolves `fatslim`, exports centered GRO/XTC/NDX, runs `fatslim apl`, parses `apl_raw` CSV (nm²→Å²). Registered in `EXTERNAL_TOOL_REGISTRY`.
- **GridMAT-MD.pl APL bridge:** `apl_method='gridmat_md'` runs original Perl GridMAT-MD.pl (`gatewizard.utils.gridmat_md_apl`, `scripts/install_gridmat_md.sh`, `GATEWIZARD_GRIDMAT_MD`). In-process `gridmat` and `vtmc` stay **GW experimental**.
- **PlotSpec reference bands:** `reference_bands` (axis x/y, min/max, color, opacity, z_order, optional border) plus `opacity` / `z_order` on `reference_lines`; matplotlib renderer draws bands/lines behind or in front of series accordingly.
- **Residue mapping utility:** `gatewizard.utils.residue_mapping` parses prep renum maps (``*_protonated_renum.txt`` / ``*_gatewizard_residue_mapping.txt``) and remaps topology (final) residue ids → original PDB numbers for analysis overlays.
- **RMSF prepare:** `calculate_rmsf(..., prepare=True)` (default via Analysis ``align``) unwraps protein/peptide across PBC and aligns to the average structure on a polymer-only in-memory copy before RMSF — so membrane-centered Fix-PBC trajectories can still yield sensible protein fluctuations.
- **Peptide Amber build path:** `D_TO_L_AMBER_MAP` + `remap_d_amino_acids_for_tleap()` remaps CCD D-aa names to stock L Amber partners (coords unchanged) before packmol-memgen / final tleap. Polymer caps FVA/FOR/ETA get a dedicated GAFF path (`peptide_cap_parametrization`) with head/tail libs under `peptide_cap_params/`; Builder injects them via `--ligand_param` / `--gaff2`, optional `--charge_pdb_delta`, and `--keepligs`. PropKa documents that CCD D names are not titrated. Cap antechamber now adds missing hydrogens (RDKit, else Amber `reduce`) before SQM and falls back to Gasteiger (`-c gas`) if abcg2/SQM still fails.
- **PlotSpec outside legend:** `entries: "manual"` with `manual_items` (label/color/marker) so publication PNG/PDF can share a curated figure legend strip matching the GUI Analysis Grid. `align` (`start` / `center` / `end`) places the strip along left/right (vertical) or top/bottom (horizontal). `swatch_width` / `swatch_height` / `border_color` / `border_width` / `box_round` mirror the GUI outside-strip chrome. Panel letters via `panel_letter` / `panel_letter_loc` / `panel_letter_fontsize` / `panel_letter_bold` / optional `panel_letter_color`. Grid renderer uses wider legend strips, larger default `wspace`/`hspace`, the GUI `font_family` when available, and extra left/top pad so outside panel letters are not clipped.
- **Peptide polymer residues:** shared `gatewizard.utils.peptide_residues` registry for L/D amino acids and native caps (FVA/FOR/ETA/ACE/NME). Visualize auto-detect labels the polymer **Peptide** (vs **Protein**) when D-aa / formyl / ethanolamine markers are present. Ligand detection, protein H-strip, equilibration restraints, and packing treat them as polymer — not GAFF ligands. Prepare allows an empty PropKa editable list (identity pass-through). Amber remap helper + warnings for formyl/ethanolamine.
- **`gatewizard.utils.ions`:** shared ion resname recognition (case-insensitive Amber `Na+`/`K+`/`Cl-`) and `tleap_neutralization_lines(cation, anion)`.
- **PlotSpec grid:** mosaic layout (`cols`/`rows`, gap, aspect, last-row align), per-panel labels/ticks/legends, line width/style, figure vs panel legend, reference lines, axis box (tick length/width, spines), and extra margins. Matplotlib GridSpec; GUI legend fontsize mapped to print-sized pt. Dashed patterns scale with linewidth.
- **Structural RMSD:** optional `reference_structure` (PDB/GRO) as the RMSD reference instead of `reference_frame`. Static PDB/GRO files in the trajectory list are dropped when DCD/XTC files are also present (they have no periodic box and broke membrane thickness).
- **Builder:** bilayer-only packing (omit `pdb_file`, set `distxy_fix` / `dims` for XY size) and free molecules via `solutes` (`--solute` / `--solute_con`, optional `--solute_inmem` / `--solute_prot_dist`). Membrane-protein jobs still pass `--pdb` and are unchanged.
- **Builder:** `Builder.cancel_preparation` stops a running job via `process.pid` process-group kill and marks `status.json` as `cancelled`.
- **Tools Fix PBC (GROMACS):** multi-select center/output index groups merge into temporary `GW_CENTER` / `GW_OUTPUT` compound ndx entries; optional `skip_cluster`; smarter lipid multi-group recommendations when `SOLU_MEMB` is absent.
- **Cluster submit:** optional Slurm **GPU type** (`gpu_type`) for typed GRES — `#SBATCH --gres=gpu:TYPE:N` when set; untyped jobs still use `#SBATCH --gpus=N`. Types are parsed from probed node GRES.

### Fixed

- **Preparation without Amber `reduce`:** `pdb4amber --reduce` no longer fails with `FileNotFoundError: reduce`. `get_clean_env` puts `CONDA_PREFIX/bin` on `PATH`. If `reduce` is still missing, Prepare drops `--reduce`, keeps tleap template hydrogens, and strips stale CONECT/LINK records (ParmEd serial / K+ LINK warnings).
- **Preparation preserve residue numbers after tleap:** tleap/`pdb4amber` merge chains onto a blank chain and write 4-column remum lines. Restore now pairs polymer residues in file order to the original PDB (chain + resid), so A/B 1–261 is not left as blank 1–522.
- **Residue mapping:** `gatewizard_to_original*` filenames parse as original→final; remapping leaves already-original axes alone and can rebuild a full-length over-remapped RMSF axis from sorted finals.
- **PropKa re-run:** repeating PropKa in the same output folder (e.g. after changing target pH) now replaces the previous ``.pka`` instead of keeping the first run’s prediction.
- **Visualize rename/renumber by selection:** only the selected atoms change when two ligands share the same resname/resnum (e.g. UNK 900); sibling copies are left alone.
- **Builder lipid17:** tleap sources ``oldff/leaprc.lipid17`` (AmberTools archives older lipid leaprcs under ``cmd/oldff/``) so lipid17 works without manually copying files next to lipid21.
- **Analysis structural (Rg/RMSD):** Amber ``.rst7`` / ``.inpcrd`` files in Trajectories are treated as restarts (not MD trajectories) — dropped when DCD/XTC are present, or rejected with a clear message instead of MDAnalysis ``Unknown coordinate trajectory format 'RST7'``. PSF/PRMTOP selection validation accepts ``.rst7`` companions via ``format=INPCRD`` and can use the RMSD **Reference PDB** as companion.
- **Tools Fix PBC (GROMACS):** default **output** group is ``System``, or the index group with the **most atoms** when ``System`` is missing — no longer the first listed group (often ``SOLU``).
- **Builder job folder:** Generate Input reuses `02_build_*` when it only contains `ligand_params/` / `peptide_cap_params/` (parametrization before build). Previously any existing folder forced a timestamped sibling, leaving GAFF files behind. If a prior `run_preparation.sh` / `status.json` is present, a timestamped folder is still created and those param caches are copied into it.
- **Builder tleap neutralization:** no longer hardcodes `addIonsRand … Na+`; uses Builder `cation` / `anion` (default **K+** / **Cl−**, matching the salt panel).
- **Structural RMSD/RMSF:** empty atom selections (e.g. default `protein and backbone` on a lipid-only system) now raise a clear error instead of writing all-NaN / blank CSV values with no message. Selection is validated on the topology **before** trajectories are loaded.
- **Equilibration (Amber):** GROUP ``ATOM`` cards now use start/end integer pairs (``ATOM 5 6``), not hyphen ranges (``ATOM 5-6``). Amber's ``rgroup``/``ch2int`` treats ``5-6`` as ``-5`` and rejects the card, so backbone restraints (including Eq6 0.1 kcal/mol) were not applied. GROUP generation also uses ``prmtop`` when no PDB is present.
- **Tools Fix PBC:** Amber/NAMD/OpenMM center recommendation is protein + bilayer. Lipid residue names are read from PSF and PDB (not only Amber prmtop), so a NAMD PSF no longer recommends protein-only.
- **Equilibration cluster metadata:** writing folder sizes (or a race with submit) no longer replaces the whole `execution` block, so `scheduler_job_id` / `remote_path` cannot be wiped.
- **Cluster job rediscovery:** parse `#SBATCH -J`, sibling `remote_path`, remote `gw_<id>.log` names, and `sacct` allocation rows so Watch/Reload can restore a wiped Slurm id.
- **PlotSpec overlay:** shared y-limits span every panel (union), and panel ylim falls back to global — structural APL Pub PNG no longer clips leaflets to the Mean-only window.
- **PlotSpec / Pub PNG:** keep panel `series_keys` through `normalize_plot_spec`, and use the panel **x** limits (not y) when `sync_x` is on — fixes empty energetic “one panel per set” publication PNGs where lines were missing or crushed into an invisible speck at t≈0.
- **Update manifest:** `releases/gui-versions.json` refreshed to GUI **1.0.13** / API **1.0.53** (was stuck at 1.0.11 / 1.0.49, so in-app update banners never appeared).
- **Equilibration (NAMD COM restraint):** insert `colvars on` / `colvarsConfig` **before** the first `minimize`/`run`. Appending them at the end of the conf caused `FATAL ERROR: Setting parameter colvars from script failed!` after step1 finished.
- **Equilibration Use in form / job metadata:** OpenMM (and other engines) recover **per-stage** ensembles from inputs — packing stays **NPgT**, and later NVT/NPT/NPAT stages no longer stick as NPT after the first barostat. Sticky recovered protocols in `equilibration_job.json` are healed on read so **Use in form** shows the real schedule.
- **Equilibration (NAMD):** `firsttimestep` now skips a folded Minimization stage and attributes its `minimize_steps` to Equilibration 1 (was writing `10000` on step2 instead of `135000` when the GUI protocol still listed Minimization).
- **Equilibration (all engines):** step6.2 / Amber step2 are NVT scaffold again; barostat onset is step6.3 / Amber step3 (classic CHARMM-GUI / original NPgT), not engine-specific.
- **Equilibration (Amber):** soft first-barostat (`taup=5.0`, `ntwr=5000`) and restraint `REF` refresh moved to `step3` (first packing barostat).
- **Equilibration resources (Amber):** Equilibration / production default to CPU×1 + GPU×1 (`pmemd.cuda`); minimization stays CPU-only. The **first packing barostat** stage (typically Eq3 / NPgT) defaults to CPU×6 `pmemd` to avoid GPU “box dimensions changed too much” aborts; later stages stay on GPU.
- **Equilibration (Amber):** `ensure_prmtop_box` runs whenever any stage uses NPT/NPAT/NPgT — including NVT-final protocols that still pack under NPgT — so `ifbox == 0` no longer blocks the first barostat.


## [1.0.53] - 2026-08-06

### Added

- **Analysis:** PlotSpec rendering helpers; structural per-file `file_strides`; energetic log stride helper (`energy_stride`)
- **Tools:** trajectory PBC fixing (`trajectory_tools` / `fix_pbc_worker`) with GROMACS / cpptraj / MDAnalysis paths
- **Equilibration resources:** per-stage CPU/GPU in `equilibration_resources.json` (engine-specific defaults; Amber picks `pmemd` vs `pmemd.cuda` per stage)
- **Equilibration (NAMD):** `gpu_resident` option on `setup_namd_equilibration` — writes `GPUresident` on the production stage only; equilibration keeps `reassignFreq`/`reassignTemp`; persisted on `equilibration_job.json`
- **Cluster mid-run progress:** sync `step*.log` (and related progress files) from node-local scratch → submit directory — batch scripts rsync every 60s; API helper SSHs to the allocated node for Watching/Pull on jobs already running
- **Cluster status:** job-status records allocated CPUs, node name, and node GPU type (from `sinfo` GRES) on `execution` for Watching cards
- **Equilibration job metadata:** if `equilibration_job.json` has only an `execution` block, infer protocol/ensemble/input_dir from `protocol_summary.json` and heal the job JSON (fixes **Use in form** after cluster Watching)
- **Equilibration (remote / Slurm):** `gatewizard.utils.cluster` — module/`sinfo` parsers, workdir strategies (scratch stage-in/out), editable batch templates, Slurm adapter (+ PBS stub), SSH/rsync helpers, and `execution` metadata on `equilibration_job.json`
- **Equilibration dual run scripts:** generate/refresh write `run_equilibration.sh` (local Executable) and `run_equilibration_cluster.sh` (module-friendly `namd3`/`gmx`/`python3`/`pmemd[.cuda]`); Slurm defaults to `bash run_equilibration_cluster.sh`
- **Equilibration failure detection:** scan stage logs / Slurm outs for FATAL / CUDA stub / Error in Stage (empty `.out` no longer hides NAMD failures)
- **Cluster probe:** list compute nodes via `sinfo -N`; batch templates support `#SBATCH --nodelist=` / `--constraint`
- **Equilibration (Amber):** full `AmberEquilibrationManager` — mdin templates for NVT/NPT/NPAT/NPgT, MDA GROUP positional restraints (no dihedrals), `run_equilibration.sh` with resume/resources, executable discovery (`pmemd.cuda` → `pmemd` → MPI → `sander`), and `amber_analysis` progress/energetic parsing
- **Equilibration templates:** generated inputs stamp GateWizard API version, local generation time (with timezone), and shared templates version (`testing` for now — protocols are still evolving) for traceability

### Changed

- **README:** GateWizard splash lockup at the top of the repo README
- **Equilibration (OpenMM):** default per-stage resources are CPU×1 + GPU×1 for minimization, equilibration, and production (OpenMM uses a single host thread)

### Fixed

- **Cluster upload:** Paramiko SFTP recursive put fails clearly on zero/partial uploads; `verify_remote_files` ensures the launched run script / `.slurm` exist before `sbatch`
- **Cluster probe:** reject help-text tokens from broken `module avail` output; surface probe errors; prefer GPU partitions via `prefer_partitions`
- **Equilibration (NAMD):** production (and any stage that finishes after the last `TIMING` print) no longer shows `0.0 ns/day` — use `Wall:` / final `WallClock:` for performance and elapsed time instead of overwriting wall time with `0.0` when promoting the final output step
- **Analysis (bilayer thickness):** when the membrane straddles the periodic z boundary, thickness no longer reports the water gap (`L_z − d` ≈ 100 Å); center the bilayer in z before lipyphilic and fold long PBC paths back to the headgroup–headgroup distance (~35-40 Å for POPC)
- **Analysis (bilayer time axis):** APL/thickness x-axis follows the sum of `file_times` instead of falling back to a tiny default dt
- **Equilibration (Amber/GROMACS):** if official ns/day is missing from the log, estimate it from wall elapsed × simulated time (completed stages included)
- **Equilibration (NVT):** Amber, NAMD, and GROMACS `01_NVT` templates are true constant-volume NVT through production (aligned with OpenMM); CHARMM-GUI’s NVT packs incorrectly matched NPT after early heating
- **Equilibration (NAMD NPAT):** steps 6.3–6.6 now use `useConstantArea` like CHARMM-GUI (they incorrectly had NPgT `useConstantRatio` / `SurfaceTensionTarget`)
- **Equilibration (GROMACS):** GPU `mdrun` lines now include `-ntmpi` (one rank per GPU) with `-ntomp`, required by GROMACS 2026 when OpenMP threads and GPUs are combined
- **Equilibration (GROMACS):** step0 energy minimisation runs on CPU only (`-ntmpi 1 -ntomp … -nb cpu -pme cpu`) — PME GPU does not support `steep`/`cg`, and GPU-capable `gmx` still requires `-ntmpi` with `-ntomp` even without GPU offload flags; MD stages still use GPU flags when requested
- **Equilibration (GROMACS):** omit unused `POSRES_FC_*` macros from MDP `define` lines (fixes grompp warnings for WATER/OTHER when those restraints are not in the topology)
- **Equilibration (GROMACS):** parse GROMACS 2026 energy-minimisation start banner (`Started Steepest Descents` / `Conjugate Gradients`) so job cards show elapsed wall time for minimization
- **Equilibration (GROMACS):** Kill MD / SIGTERM often still writes `Performance` + `Finished mdrun` before `nsteps` is reached — no longer treat that as stage completion or force progress to 100%; keep actual steps/ns and mark the stage interrupted

## [1.0.52] - 2026-07-25

### Fixed

- **Equilibration (GROMACS):** `run_equilibration.sh` now applies UI CPU/GPU settings on every `mdrun` (`-ntomp`, `-nb gpu`, `-pme gpu`, `-gpu_id`)
- **Equilibration (OpenMM):** run scripts pass `--device` / `--threads`; CPU compute target sets `PLATFORM=CPU`; `openmm_run.py` honors those flags via platform properties
- **Equilibration resume:** refreshing `run_equilibration.sh` preserves CPU/GPU settings from `equilibration_resources.json`

### Notes

- **NAMD** already emitted `+p` / `+devices`; unchanged. Amber equilibration remains unimplemented.

## [1.0.51] - 2026-07-22

### Added

- **Equilibration job metadata:** `equilibration_job.json` write/infer (`equilibration_job_metadata.py`) — input directory, ensemble, and protocol for GUI job cards and **Use in form**
- **GROMACS minimization progress:** energy-minimization logs report step count and wall time (not ns/day); `converged_early` when EM finishes before `nsteps`

### Fixed

- **Equilibration resume (OpenMM):** stage completion and resume point use log-based progress (aligned with GUI); canonical stage order/labels (`Equilibration 1`…`Production`); interrupted mid-stage-2 resumes **Equilibration 2** (not stage 1)

## [1.0.50] - 2026-07-21

### Added

- **Equilibration:** stage-level continue — `get_equilibration_resume_point()` and `RESUME=1` support in generated `run_equilibration.sh` (NAMD, GROMACS, OpenMM); skip completed stages and restart the first incomplete stage from the beginning

### Fixed

- **OpenMM:** `parse_openmm_log()` uses stage-local **Progress (%)** so per-stage simulated ns is correct when stages chain via `-irst` (cumulative Step values no longer inflate ns across rows)

## [1.0.49] - 2026-07-21

### Added

- **Engines:** `list_md_engine_candidates()` includes a `variant` field (`CPU` / `CUDA` / `OpenCL` / …) for GROMACS (`gmx --version` GPU support), NAMD (install path), and OpenMM (best available platform)

### Changed

- **Docs:** clarify conda GROMACS CPU vs CUDA — prefer CPU by default; CUDA matchspec is fragile next to OpenMM/`cudatoolkit` (solver hang, not an EULA prompt); document gatewizard-gui bootstrap defaults and `GATEWIZARD_CONDA_GROMACS_CUDA`

## [1.0.48] - 2026-07-15

### Fixed

- **Engines:** detect NAMD version from `Info: NAMD x.y.z` banner (was skipped as noise) and fall back to version in the install path (e.g. `NAMD_3.0.2_...`)

## [1.0.47] - 2026-07-13

### Added

- **Conda:** recommend `gromacs` from conda-forge in `environment.yml` (GUI bootstrap installs CUDA-then-CPU on Linux)
- **Engines:** `list_md_engine_candidates()` discovers NAMD / GROMACS (+ GMXRC) / OpenMM installs for version pickers
- **GROMACS:** run scripts only `source` GMXRC when provided (no hardcoded `/usr/local/gromacs`); works with conda `gmx`

## [1.0.46] - 2026-07-11

### Added

- **Preparation:** `strip_protein_hydrogens()` / `count_protein_hydrogens()` — remove protein H only (ligands/hetero kept)
- **Builder:** optional `remove_protein_h`; warns when protein hydrogens are detected
- **GROMACS equilibration:** positional restraints for `water`, `ions`, `other`, and custom MDAnalysis selections (NAMD/OpenMM parity); MDP macros `POSRES_FC_WATER` / `ION` / `OTHER`
- **Preparation:** `detect_terminal_caps()` / `is_already_capped()` to detect ACE/NME/NMA before re-capping

### Fixed

- **Preparation:** protein capping no longer drops ligands, waters, or ions that share a chain/segment with the protein
- **Preparation:** hydrogen stripping works when PDB topology lacks an `elements` attribute (guess elements / name fallback)
- **GROMACS equilibration:** POSRES use local atom indices for multi-copy ParmEd `system1` proteins; lipid includes target `system2` (not ions)
- **Builder:** stop premature post-process after async launch (false “No bilayer PDB” / “File conversion failed” warnings)

## [1.0.45] - 2026-07-10

### Added

- **Packmol hydration:** cavity fill via PACKMOL (volume estimate, job prep, run, custom input)
- Bundled TIP3P water template, tests, examples, and API docs

### Fixed

- PACKMOL runs via stdin on AmberTools Memgen (fixes input parsing errors)
- Job-relative paths, fixed solute in input, corrected TIP3P geometry
- Volume estimate returns free grid points for GUI ghost-water preview

### Changed

- Builder default `notprotonate=True` so packmol-memgen keeps PropKa residue names (GLH/ASH/…)

## [1.0.44] - 2026-07-03

### Added

- Builder passes packmol-memgen `--dist` with GateWizard default `12 Å`

### Changed

- Builder default water layer thickness (`dist_wat`) is now `26 Å`

## [1.0.43] - 2026-07-01

### Removed

- The `gatewizard` console command — this package is a Python library only; use [gatewizard-gui](https://github.com/franciscoadasme/gatewizard-gui) for the desktop app

## [1.0.42] - 2026-06-26

### Fixed

- PSIQUE SS results are re-keyed to structure chain IDs (e.g. `PROT` segid → `A`) so assignments are not silently dropped as coil
- Fall through to PDB records / CA-angle heuristic when PSIQUE returns no helix or strand coverage
- Protein-only PSIQUE input PDB now uses normalized chain IDs from our structure writer

## [1.0.41] - 2026-06-26

### Fixed

- PSIQUE secondary structure assignment retries on a protein-only temp PDB when the full structure fails (e.g. CHARMM/NAMD EPW extra-point waters with unknown elements)
- Shared `resolve_pdb_chain_id()` for CHARMM-style long segids (`PROT`, `MEMB`, …) so SS keys use the PDB chain letter instead of the segment name

## [1.0.40] - 2026-06-19

### Added

- `compute_orientation_transform()` and `apply_orientation_transform()` to apply MemPro orientations to a full structure via rigid-body fit
- `StructureManager.apply_mempro_orientation()` for the same workflow on a loaded structure

### Fixed

- Secondary structure assignment still tries PSIQUE first; if PSIQUE fails or returns no results (e.g. on Windows), the API falls through to PDB HELIX/SHEET records and then the CA-angle heuristic instead of leaving SS unassigned
- Export `assign_secondary_structure_map()` for callers that need per-residue SS without StructureManager
- Preparation shell script exports `AMBERHOME` and `CONDA_PREFIX/bin` on `PATH` for tleap on macOS
- Embed absolute `loadPDB` path in `leap_parametrize.in` at generation time (macOS `sed -i` incompatibility left `PREPARED_PDB_PLACEHOLDER` unreplaced)
- Run tleap via `subprocess_argv_for_script()` with `stdin=DEVNULL` to avoid non-interactive `tl_getline` failures
- `resolve_conda_executable()` and improved `subprocess_argv_for_script()` run conda env scripts with the active env's Python, fixing PropKa and pdb4amber after the GUI runtime folder move left stale shebang paths

## [1.0.39] - 2026-06-19

### Fixed

- `subprocess_argv_for_script()` runs conda wrapper scripts via explicit interpreter argv, fixing `pdb4amber` ENOENT on macOS when the env path contains spaces (e.g. `Application Support`)
- `run_pdb4amber_with_cap_fix()` and builder `pdb4amber` step use the new subprocess argv helper

## [1.0.37] - 2026-06-19

### Fixed

- `run_pdb4amber_with_cap_fix()` resolves `pdb4amber` from `CONDA_PREFIX/bin` before subprocess execution, fixing Prepare failures in packaged desktop apps (e.g. GateWizard GUI on macOS) where `PATH` is minimal and the bare `pdb4amber` command was not found

## [1.0.36] - 2026-06-08

### Fixed

- PyPI publish blocked by MemPrO VCS dependency in optional extras — removed `mempro @ git+...` from `pyproject.toml` metadata (PyPI forbids direct URL dependencies in published wheels)

### Changed

- MemPrO install moved to `requirements-orientation.txt`, pinned to GitHub release `v0.1.0`
- Updated install docs and dependency messages for `gatewizard[full]` + orientation workflow

## [1.0.35] - 2026-06-07

### Changed

- Equilibration stage 4 (step 6.4) now uses a **1 fs** integration timestep across NAMD, GROMACS, and OpenMM default protocols and templates, instead of the CHARMM-GUI default 2 fs jump at this stage. Stages 5–6 and production remain at 2 fs. This improves stability for membrane systems still equilibrating box dimensions under NPT/NPAT/NPγT.

## [1.0.34] - 2026-05-01

### Fixed

- `run_structural_analysis()` RMSF `residue_number` mode now returns numeric residue IDs as x-values instead of mixed `"{resname}{resid}"` strings, so downstream plots and data consumers receive a consistent numeric series for this mode

## [1.0.33] - 2026-05-01

### Fixed

- Fix TrajectoryAnalyzer to use instance attributes (self.topology, self.trajectories) instead of temporary locals when creating MDAnalysis Universe and when loading individual trajectory files to count frames, preventing incorrect file/path usage when handling multiple trajectories.

## [1.0.32] - 2026-05-01

### Added

- `rmsf_xaxis_type` parameter in `run_structural_analysis()` — controls RMSF x-axis labeling with three modes: `"residue_number"` (default), `"residue_type_number"` (e.g. `ALA42`), and `"atom_index"`

### Fixed

- `TrajectoryAnalyzer` used stale `self.trajectories` / `self.topology` references instead of the resolved `tmp_trajs` / `tmp_top` variables when loading trajectories, causing incorrect universe construction

## [1.0.31] - 2026-04-30

### Fixed

- `NameError: name 'Any' is not defined` in `namd_analysis.py` — added `Any` to `typing` imports

## [1.0.30] - 2026-04-30

### Added

- API-oriented analysis helpers in `gatewizard.utils.namd_analysis`:
  - `run_structural_analysis()` for RMSD, RMSF, distance, and radius of gyration
  - `list_namd_energy_properties()` for NAMD log property discovery
  - `run_energetic_analysis()` returning JSON-serializable multi-series data


## [1.0.29] - 2026-04-27

### Added

- `parametrize_ligand_from_system_pdb()` to centralize extraction plus parametrization

## [1.0.28] - 2026-04-27

### Changed

- Removed `mempro` from PyPI dependencies (PyPI does not allow direct git URL dependencies); must be installed manually with `pip install git+https://github.com/pstansfeld/MemPrO.git`
- Added manual MemPrO installation instructions to README under External Requirements

## [1.0.27] - 2026-04-27

### Added

- Beta warning message displayed in the title bar next to the app name, indicating the app is not ready for production use

### Added

- **MemPrO integration** for membrane protein orientation in the Visualize tab
  - New collapsible "MemPrO Orientation" section with Run/Load Orient Folder buttons
  - GUI controls for key options: dual membrane, peripheral, B-factor weighting, flip, CPUs, membrane thickness, grid size, iterations
  - Ranked results list with potential/hits scores; click any rank to load the oriented PDB
  - Background execution with orange status bar indicator
  - New `gatewizard.core.mempro` API module (`MemPrO`, `OrientationResult`, `MemProError`)
  - API documentation, test suite, and 12 example scripts

### Changed

- Use official PSIQUE Python module instead of bundled binary and wrappers.

### Fixed

- **Propka crash** on proteins with OXT atoms (`ValueError: list.remove(x): x not in list`): OXT atoms are now stripped from a temporary PDB before running propka
- Keep HET atoms when adding caps (#10)

## [1.0.26] - 2026-03-29

### Added

- **Initial/Final 2D structure toggle** on each ligand card: view the PDB-derived structure (Initial) or the parametrized mol2 structure with correct bond orders (Final)
- Auto-switch to Final view after successful parametrization or when cached results are detected
- GAFF→SYBYL atom type conversion for loading antechamber mol2 files into RDKit (`_GAFF_TO_SYBYL` mapping, `_load_gaff_mol2()`, `_mol2_has_gaff_types()`)
- SS Assignment segmented button (PSIQUE / PDB / Heuristic) in Visualize controls to manually select the secondary structure method
- **MDAnalysis-based atom selections for equilibration restraints:**
  - `DEFAULT_SELECTIONS` class attribute with MDAnalysis selection strings for all 7 standard restraint categories
  - `count_selection_atoms()` — count atoms matching any MDAnalysis selection expression
  - `get_default_selections()` — build selection dict with auto-detected `ligand_<RESNAME>` entries for non-standard residues
  - `count_all_selections()` — count atoms for all selections in one call
  - `generate_restraints_file_mda()` — generate restraint PDB using MDAnalysis selections instead of heuristic
  - `generate_restraints_file()` now accepts optional `selections` parameter to use MDAnalysis mode
  - GUI: atom count labels, gear button (⚙) to edit selections, Add Selection (+) button per stage
  - GUI: auto-detect ligands when input folder is selected
  - New equilibration example 08 demonstrating MDAnalysis selection features

### Changed

- Default SS assignment order is now PSIQUE → PDB records → heuristic (was PDB → PSIQUE → heuristic)
- SearchableComboBox dropdown is now a floating overlay instead of an inline child (no longer expands the parent section)
- SearchableComboBox arrows changed from filled triangles to V-shape chevrons matching native CTk style
- Removed complex `_infer_bond_orders()` logic; 2D ligand images now use simple PDB loading for Initial view

### Fixed

- Removed DrawEngine monkey-patch; `circle_shapes` drawing method already renders V-shape arrows natively
- Replaced Unicode sort arrows (▲/▼) in Preparation frame with PIL-drawn images
- GAFF atom types (`ca`, `c3`, `os`, etc.) in antechamber mol2 files no longer cause RDKit `Element not found` errors

## [1.0.25] - 2026-03-25

### Added

- **Transform Structure** dialog in the Visualize frame with three tabs: Rotate, Translate, and Align
  - Rotate: rotate selected or all atoms around X/Y/Z axis by arbitrary angle, with selectable pivot (selection centroid or origin)
  - Translate: translate atoms by displacement vector (X, Y, Z in Å), plus Center at Origin button
  - Align: align a selection's principal direction (SVD) to a target axis, with optional secondary axis alignment
  - MDAnalysis selection expressions supported for all operations
  - Preview shows transformed atom positions (yellow glow at destination) before applying
  - Non-modal dialog allows rotating the 3D view while the dialog is open
- `rotate_atoms()`, `translate_atoms()`, `center_atoms()`, `align_to_axis()` methods in `MolecularViewer` API
- `_axis_rotation_matrix()` and `_rotation_matrix_from_vectors()` helper functions in `gatewizard.core.viewer`
- `ProteinStructure.refresh_residue_coords()` method to sync residue CA/O coords after transforms
- `_reassign_ss()` / `_reassign_ss_gui()` helpers to recalculate secondary structure after coordinate changes
- Four new viewer examples: 12 (rotate), 13 (translate/center), 14 (align to axis), 15 (primary+secondary alignment)
- Coordinate Transformations section in API docs (`docs/api/viewer.md`) with Examples 12–15

### Fixed

- Secondary structure now updates correctly after all coordinate transformations (was stale because `Residue.ca_coord` / `o_coord` became detached after atom coord reassignment)
- `build_bonds()` now calls `refresh_residue_coords()` automatically so tube_ss, cartoon, and backbone representations reflect coordinate changes
- Auto-detect first selection (e.g. Protein) now shows delete (X) button — changed guard from `idx > 0` to `sel.name != "All"`
- Unicode arrow `→` replaced with `->` in align messagebox to avoid rendering issues in tkinter

## [1.0.24] - 2026-03-21

### Fixed

- `psique` executable now auto-sets executable permission on first use (pip strips execute bits from package data files)
- Improved psique error messages: distinguish "not found" from "no SS results for small structures"
- Updated viewer example 11 with real protein coordinates (2MVJ residues 1-20) for proper psique testing
- Added Viewer Module to mkdocs documentation navigation

## [1.0.23] - 2026-03-21

### Fixed

- Version bump to fix tag/release mismatch from v1.0.21/v1.0.22

## [1.0.20] - 2026-03-21

### Added

- VTK-based 3D molecular viewer replacing the old matplotlib Visualize frame
- New `gatewizard.core.viewer` module with `MolecularViewer` API for programmatic structure loading, inspection, selection, editing, and saving
- MDAnalysis-based PDB parsing (replaces BioPython dependency)
- Seven molecular representations: VDW, Ball & Stick, Sticks, Cartoon, Tube SS, Backbone, Surface
- Multiple named selections with independent representation, color scheme, quality, material, and SS color settings
- Selection criteria: All, Protein, Backbone, Sidechain, Water, Ligand, Chain, Residue range, Around selection
- Auto-detect molecules (protein, water, individual ligands) with sensible defaults
- Structure editing: rename chains, rename residues, renumber residues, delete atoms
- VTK offscreen rendering widget (`VTKFrame`) with mouse rotation/pan/zoom and fog/depth cueing
- SSAO ambient occlusion and shadow map rendering passes
- High-resolution image export (PNG, JPEG, TIFF, BMP) with configurable scale and transparent background
- Viewpoint save/load as JSON (camera, selections, rendering settings)
- Drag-reorder selections in the GUI panel
- Per-selection settings dialog with live preview (quality, sizes, material presets, SS colors)
- `vtk>=9.0.0` added to project dependencies
- `MolecularViewer` exported at package level (`from gatewizard import MolecularViewer`)
- `VTKFrame` widget exported from `gatewizard.gui.widgets`
- Viewer test suite (`test_viewer.py`) with 10 example scripts covering the full API
- API documentation in `docs/api/viewer.md`

### Changed

- Moved `psique` executable from `utils/` to `tools/` (with TODO for future pip import)
- Blocking `wait=True` option in `Builder.prepare_system()` so scripts can run multiple systems sequentially
- New `Builder.wait_for_completion(job_dir)` method for waiting on an already-launched job
- Ligand parametrization module (`gatewizard.tools.ligand_parametrization`) with full AMBER/GAFF2 workflow
- Automatic detection of non-standard (ligand) residues in PDB files via HETATM scanning
- Ligand extraction, antechamber atom typing, parmchk2 missing parameter generation, and tleap .lib creation
- 2D molecular structure visualization using RDKit
- GUI widget (`LigandParamWidget`) in the Builder frame for interactive ligand detection, viewing, and parametrization
- Builder integration: `--ligand_param` and `--gaff2` flags for packmol-memgen, GAFF2/ligand loading in tleap parametrization
- New `ligand_params` configuration key in Builder for passing parametrized ligand files
- Builder example tests 19–24 covering ligand detection, extraction, parametrization, command building, and 2D imaging
- API documentation for all ligand parametrization functions and classes in `docs/api/builder.md`

### Changed

- Builder `_build_command()` now appends ligand parameter flags when ligands are present
- Builder `_create_tleap_input()` loads GAFF2 and ligand .frcmod/.lib files before `loadPDB`
- Builder bash execution script includes ligand parameter loading in tleap section
- Updated `gatewizard.tools.__init__` exports with all ligand parametrization public API

### Fixed

- Fixed Pillow deprecation warning: replaced `Image.getdata()` with `get_flattened_data()` (Pillow >=12 compat)
- Test suite now auto-cleans `./systems/` output directories after example execution

### Fixed (repo)

- Resolved Git lock file issue blocking commits in GitHub Desktop
- Added `psique` executable to version control (previously untracked)

### Removed

## [1.0.19] - 2026-02-12

### Fixed

- Fixed equilibration bug where bilayer PDB with CRYST1 record was not being copied to output directory
- Fixed NAMDEquilibrationManager initialization to use correct directory (output_dir where files are copied)
- Box dimensions now correctly read from bilayer\_\*\_lipid.pdb file for NAMD equilibration configurations

## [1.0.18] - 2026-02-12

### Fixed

- Fixed missing equilibration templates in package distribution by correcting MANIFEST.in
- Equilibration NAMD template files (.inp) are now properly included when installing the package

## [1.0.17] - 2026-01-21

### Fixed

- Corrected water model availability: replaced non-existent `tip4p` with `tip4pd` (TIP4P-D)
- Fixed leaprc file mappings for all water models (tip4pd, tip4pew, opc3, spceb, fb3)
- Each water model now correctly maps to its specific leaprc file

## [1.0.16] - 2026-01-21

### Changed

- Replaced Unicode icons with basic ASCII symbols for better terminal compatibility
- Warning icon (⚠️) replaced with "WARNING:" text
- Bullet points (•) replaced with dashes (-)
- Check marks (✓) replaced with "[OK]"
- Cross marks (✗) replaced with "[ERROR]"

## [1.0.15] - 2026-01-21

### Changed

- Force field validation now shows warnings instead of blocking preparation for unvalidated combinations
- Updated force field compatibility matrix based on literature validation references
- Added comprehensive validation references ([1-6]) to force field module with DOI links
- Updated water model compatibility: TIP3P validated with ff14SB+lipid17/lipid21, OPC with ff19SB+lipid21
- ff15ipq now correctly marked as protein-only (not validated with lipid force fields)
- Updated recommendations: membrane (TIP3P+ff14SB+lipid21), latest (OPC+ff19SB+lipid21)

### Fixed

- Force field combinations now properly categorized as validated, recommended, or unvalidated
- Users can now test experimental force field combinations at their own risk with clear warnings

## [1.0.14] - 2026-01-15

### Changed

- Documentation update

## [1.0.13] - 2026-01-15

### Added

- Zenodo link creation

### Fixed

- PyPI badged was fixed

## [1.0.12] - 2026-01-14

### Fixed

- Fixed PyPI publishing workflow by removing duplicate publish job
- Corrected workflow configuration to properly trigger PyPI upload on release

## [1.0.11] - 2026

### Fixed

- Automatic release creation to GitHub and PyPI from tags

## [1.0.10] - 2026

### Fixed

- Automatic release creation from tags testing

## [1.0.9] - 2026

### Fixed

- Automatic release creation from tags testing

## [1.0.8] - 2026

### Fixed

- Automatic release creation from tags

## [1.0.7] - 2026

### Added

- Automatic release creation from tags
- CHANGELOG.md file to track project changes
- It was switched to PyPI Trusted Publishing

### Changed

- Updated test documentation to clarify pytest installation requirement

### Fixed

- NPAT equilibration protocol was updated to match the NPgT

### Removed

- GateWizard version from the main GUI

## [1.0.6] - 2025

### Added

- CHANGELOG.md file to track project changes
- It was switched to PyPI Trusted Publishing

### Changed

- Updated test documentation to clarify pytest installation requirement

### Fixed

- NPAT equilibration protocol was updated to match the NPgT

### Removed

- GateWizard version from the main GUI

## [1.0.5] - 2025

### Added

- CHANGELOG.md file to track project changes

### Changed

- Updated test documentation to clarify pytest installation requirement

### Fixed

- NPAT equilibration protocol was updated to match the NPgT

### Removed

- GateWizard version from the main GUI

## [1.0.4] - 2025

### Added

- Initial release of GateWizard
- Modern GUI built with CustomTkinter
- Protein structure preparation and cleaning
- Propka integration for pKa calculations
- Protein capping with ACE/NME termini
- Amber force field support (ff14SB, ff19SB)
- Membrane system building
- NAMD equilibration protocol generation
- NAMD log file analysis tools
- Molecular viewer integration
- Comprehensive API documentation
- User guide and troubleshooting documentation
