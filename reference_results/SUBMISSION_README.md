# Molecular structures from merged HR-AFM scans

Hackathon challenge 1.4: Molecular Structure Determination by High-resolution Scanning Probe Microscopy

**Team:** _add names_  |  **Licence:** _add licence_

## Summary

Several constant-height CO-tip scans of one molecule go in. Ranked molecular structures, side-group probabilities and a verdict ("consistent", "leading candidate" or "not identified") come out.

1. **Merge** all scans into one low-noise 3D data set, for frequency shift and current.
2. **Propose** ring skeletons with fast PPAFM simulations.
3. **Refine and rank** them with a density-based AFM model, in absolute Hz, at three tip heights together.
4. **Test** every edge position for side groups, including groups that stick out of the plane.
5. **Cross-check** the result with PPAFM.

| Molecule | Misfit (0 = perfect) | Result |
|---|---|---|
| TOAT (known) | 0.27 | Six rings, central N and three O positions found blind; one extra O |
| TOAT-Cl-2Br (known) | 0.43 (true structure 0.32) | Search failed; the method reported "not identified" |
| meteorite0 | 0.38 | Leading candidate: C33H20N2O3, eight fused rings. Not identified |
| meteorite1 | 0.44 | Not identified |
| meteorite2 | 0.51 | Not identified; flat fused-ring chain supported in the straight section |

**How to read the misfit.** True structures of the two known molecules score 0.27-0.32. The best wrong structures found for them score 0.36-0.43. A value near 0.38 is therefore a lead and not proof.

---

## The method, from input to structure

### Step 1. Input

For each scan, three GXSM NetCDF files: frequency shift, topography and tunnelling current. All scans in one folder must show the same molecule.

The topography channel holds only the fixed tip height in constant-height mode. It is used to find freshly scanned pixels, because some images contain older data pasted in, and to assign a height to each scan.

### Step 2. Align and merge the scans

The idea comes from localisation AFM (Heath et al., Nature 2021): many imperfect images of one object hold more than any single one.

1. Scans are resampled to 0.1 A pixels and filtered to molecule-sized detail (0.35-1.8 A).
2. Each scan is shifted, to sub-pixel precision, onto the merge of the others. Drift inside an image is corrected and tip jumps are masked.
3. The scans were taken at different tip heights, so plain averaging would blur real changes. Each pixel is instead fitted with a smooth curve of signal against height.
4. The same alignment is applied to the current.

| Molecule | Scans | Noise, one scan (Hz) | Noise, merged (Hz) | Gain |
|---|---|---|---|---|
| TOAT | 10 | 0.087 | 0.062 | 1.42 |
| TOAT-Cl-2Br | 20 | 0.101 | 0.066 | 1.52 |
| H2Pc | 15 | 0.235 | 0.172 | 1.36 |
| meteorite0 | 5 | 0.203 | 0.157 | 1.29 |
| meteorite1 | 16 | 0.209 | 0.108 | 1.94 |
| meteorite2 | 10 | 0.141 | 0.115 | 1.23 |

![Merged scans](figures/figure1_merging.png)

One scan beside the merged data, with the bond-ridge map. Scale bars 5 A.

### Step 3. Bond-ridge map

Localisation AFM records the highest points of each frame. Bonds look like lines, so here each scan votes for crest lines:

1. The scan is smoothed by 0.3 A and the curvature is measured at each pixel.
2. A crest is a place where the signal falls steeply to both sides and stays flat along the line. Its position is calculated to better than one pixel.
3. Each crest point adds a 0.14 A Gaussian spot. Lines seen in many scans become bright.

The map guides the eye. It does not enter the score, and its lines are not true bond lengths, because the bending CO shifts and sharpens them.

### Step 4. Propose ring skeletons (PPAFM)

A fast search grows structures from five- and six-membered rings, one ring at a time. Each candidate is simulated with the PPAFM engine (Lennard-Jones forces, flexible CO) and compared with one merged image. The best few dozen are kept at every step.

For the meteorite molecules, the best-fitting straight chains were used as extra starting points.

### Step 5. Simulate with a density-based model

This is our own implementation of the physics used by DBSPM. The DBSPM package itself was not run.

| Part | What it describes |
|---|---|
| Overlap of the electron densities of molecule and CO | Repulsion: bright rings and bonds |
| Van der Waals attraction, including the metal tip behind the CO | Dark halo |
| CO as a rigid lever on a spring | Sharpened and shifted contrast |
| Force gradient averaged over the oscillation | Frequency shift in Hz (30,210 Hz, 1800 N/m) |

Densities are sums of free-atom densities. In a test on TOAT they fitted as well as DFT densities.

### Step 6. Refine and rank

- Rings are added, removed, resized or moved, and edge groups are changed (N, NH, O, S, CH2, C=O, OH, CH3, COOH).
- For every candidate, position, rotation, tilt, tip properties and a separate height for each ring are fitted at three tip heights together.
- The misfit counts absolute frequency shift and 0.3-1.5 A detail equally, so matching only the outline scores badly.
- Extra rings and groups, and atoms placed outside the molecule, carry a penalty.
- The final list holds only neutral structures with complete valences.

### Step 7. Side groups and confidence

Each free edge atom is tried with every group and refitted. Differences in misfit are turned into probabilities, using a scale calibrated on TOAT, where the answer is known. These probabilities assume that the ring framework is right.

### Step 8. Cross-check with PPAFM

The final atom positions are simulated again with PPAFM and compared with the density-based image and the measurement.

---

## Results

### Validation on known molecules

![Validation](figures/figure2_validation.png)

(a) Blind result for TOAT. Ring atoms lie within 0.11 A (r.m.s.) of the true positions. The uppermost O, on the outer ring, is wrong. (b) Groups tried on the true skeleton: C=O, the correct one, fits best.

- On TOAT's 12 edge sites, the right class of group ranked first at 9. All three mistakes were a small O or N group where there is only H.
- C=O, OH and NH2 cannot be told apart, and neither can Cl and Br. Wrongly placed CH3, Cl or COOH groups are clearly rejected.

### Chain type in the meteorite molecules

![Chain types](figures/figure3_chains.png)

A flat zigzag chain of fused six-membered rings fits best in all three. It is nearly tied with a 6-5 ladder with NH bridges in meteorite0 (0.335 against 0.340) and with a straight chain in meteorite2 (0.320 against 0.327). meteorite1 fits poorly even so (0.545). Saturated rings and alkyl chains fit worse, least decisively in meteorite0.

### Candidate structures

![Candidates](figures/figure4_meteorites.png)

Best candidates with complete valences. In meteorite1 and meteorite2 the long stripes are not reproduced, so those drawings should not be read as structures.

**meteorite0, leading candidate:** C33H20N2O3

    CC1=CC2=C(O)c3ccc4c(ccc5c4cnc4c6cnc7cc(C(=O)O)ccc7c6ccc54)c3C2=CC1

| Position | Best group | Probability |
|---|---|---|
| Top | CH3, out of plane | 0.85 |
| Top, beside it | CH2 in the ring, out of plane | 0.88 |
| Lower end | COOH | 0.55 |
| Two sites on the long edge | N or O in the ring | 0.77 and 0.62 |
| Right of the top ring | small O or N group, undetermined | 0.44 |

Six variants score 0.383-0.404 and cannot be separated. They share the same eight-ring framework, the COOH and the CH3.

### Comparison with PPAFM

![PPAFM check](figures/figure5_ppafm_check.png)

Same fixed atom positions in both models, with the tip settings of each model refitted. r is the correlation with the measurement. Each image has its own grey scale.

| Structure | Misfit, PPAFM | Misfit, density-based |
|---|---|---|
| TOAT, true | 0.399 | 0.325 |
| TOAT, best wrong structure | 0.445 | 0.363 |
| meteorite0, candidate | 0.610 | 0.379 |
| meteorite0, best structure of our earlier PPAFM-only method | 0.661 | 0.491 |

- Both models prefer the true TOAT structure and the new meteorite0 candidate.
- For the meteorite0 candidate the density-based model matches better, in pattern (r = 0.93 against 0.89) and in Hz. For TOAT the patterns match about equally well.
- PPAFM gives weaker attraction than measured, which raises its misfit in Hz. Our PPAFM set-up leaves out the pull of the metal tip.
- PPAFM does not separate the six meteorite0 variants either (0.57-0.61).
- The check is only partly independent: atom positions come from the density-based fit, and PPAFM proposed the starting skeletons.
- r depends on the tip settings, so small differences between the models should not be over-read. Misfits here differ slightly from those in the first table, because only tip settings are refitted.

---

## Running the code

    pip install -r code/requirements.txt
    cd code
    gcc -O3 -ffast-math -fopenmp -shared -fPIC colever.c -o colever.so -lm
    g++ -fPIC -std=c++11 -O3 -fopenmp -shared PATH_TO_PPAFM/cpp/ProbeParticle.cpp -o PP.so

    python run_pipeline.py SCAN_FOLDER OUTPUT_FOLDER --minutes 45

PPAFM 0.4.1 source: https://github.com/Probe-Particle/ppafm . Allow about an hour on four cores.

Outputs: `merged.npz` (all heights, frequency shift, current, ridge maps) and `structures.json` (ranked structures, misfit, verdict, SMILES). Add `--merge-only` to stop after merging.

To repeat the PPAFM comparison:

    python ppafm_check.py OUTPUT_FOLDER/merged.npz ../results/TOAT_fitted.xyz check.png --heights 13.95,14.25,14.6

| File | Purpose |
|---|---|
| `run_pipeline.py` | Complete automatic run |
| `lafmstack.py` | Alignment, merging, bond-ridge maps |
| `afmsolve.py` | Fast ring growth with PPAFM |
| `fdbm.py`, `colever.c` | Density-based model and CO bending |
| `refine.py`, `grow_job.py`, `zfit_job.py` | Fitting, structure search, ring heights |
| `audit_job.py`, `ladder_job.py` | Side-group test, chain-type ranking |
| `tipasym_job.py` | Test of a tilted or uneven CO tip |
| `lewis.py`, `common.py` | Valence check and SMILES, helpers |
| `ppafm_check.py` | Comparison of PPAFM with the density-based model |

| Result file | Content |
|---|---|
| `candidate_structures.csv` | Ranked candidates with SMILES, misfit and status |
| `meteorite0_side_groups.csv` | Probability of each group at each edge site |
| `chain_types.csv` | Misfit of every chain type |
| `merging_quality.csv` | Noise before and after merging |
| `meteorite0_candidate.xyz`, `TOAT_fitted.xyz` | Fitted atom positions; idealised rings, not energy-relaxed |

The measurements belong to the challenge organisers and are not included.

**What runs automatically.** `run_pipeline.py` was tested from raw scans to final list on two known molecules:

| Molecule | Automatic result | Misfit |
|---|---|---|
| TOAT | All six rings (0.11 A r.m.s.), central N and all three true O positions found. Three extra O groups were added | 0.24 |
| TOAT-Cl-2Br | Wrong rings; reported "not identified" | 0.43 |

The TOAT run took 65 minutes. It shows that the verdict "consistent" supports the ring framework, not every side group: extra small O groups can lower the misfit. The results in the first table for TOAT and the meteorites were made with the same modules step by step, and the meteorite searches had extra starting chains. The two H2Pc orientations were merged by hand.

## Limits

- **Search:** one of two blind tests failed, although the true structure scored much better than anything the search found.
- **Stripes:** the parallel stripes in the meteorite images are not fully reproduced. A tilted or uneven CO tip changed the misfit by less than 0.02.
- **Geometry:** rings are idealised with fitted heights, not relaxed on Cu(111). Electrostatic forces are left out.
- **Current:** current maps are merged but not scored. The merged H2Pc current is worse than a single scan and should not be used.
- **Calibration:** side-group probabilities rest on one known molecule.

## Next steps

1. Record 5-10 repeat scans at each of three fixed heights; that is where merging helps most.
2. Relax the meteorite0 variants on Cu(111) with DFT and add electrostatics.
3. Calibrate on more molecules with known structures.

## References

- G. R. Heath et al., Localization atomic force microscopy, Nature 594, 385 (2021)
- PPAFM: https://github.com/Probe-Particle/ppafm
- DBSPM: https://github.com/SPMTH/DBSPM
- Meteorite molecules and imaging conditions: https://iopscience.iop.org/article/10.3847/PSJ/ae9a8d
