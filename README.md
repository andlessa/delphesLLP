# DelphesLLP

This is a modified version of [Delphes](https://github.com/delphes/delphes) for
simulating long-lived particles (LLPs). This file describes only how it differs
from the original Delphes code. For general documentation on installing and
running Delphes, see the [Delphes website](https://delphes.github.io) and the
`README` file.

## Summary of changes

| Type | File(s) | Description |
| --- | --- | --- |
| New module | `modules/BSMFilter.{h,cc}` | Selects BSM particles from the generator record and stores their mothers, direct daughters, final-state descendants and the remaining stable particles |
| New module | `modules/SimpleCalorimeterTiming.{h,cc}` | `SimpleCalorimeter` with a readout time window and calorimeter geometry cuts |
| New reader | `readers/DelphesPythia8Matched.cpp` | Runs Pythia8 with MLM jet matching on an LHE file and passes events straight to Delphes |
| Modified | `modules/FastJetFinder.{h,cc}` | Computes `ChargedPTPV`; optional removal of displaced charged inputs before clustering |
| Modified | `modules/TreeWriter.cc` | Writes `Jet.ChargedPTPV` and the `GenParticle` isolation fields to the output |
| Modified | `classes/DelphesClasses.{h,cc}` | New `ChargedPTPV` field in `Candidate` and `Jet`, and isolation fields in `GenParticle` |
| Modified | `classes/DelphesPythia8Reader.{h,cc}`, `readers/DelphesPythia8.cpp` | Stores event counts and the cross section in the output tree |
| Modified | `modules/ModulesLinkDef.h` | Registers the two new modules in the ROOT dictionary |
| Build | `doc/genMakefile.tcl`, `Makefile`, `readers/CMakeLists.txt` | Builds `DelphesPythia8Matched` when Pythia8 is available |
| Tests | `tests/test_fast_jet_finder_llp.py` | Tests for the `FastJetFinder` additions |

## New modules

### BSMFilter

`BSMFilter` takes the generator particles (`Delphes/allParticles` by default)
and selects the particles that pass:

- `PTMin`: minimum transverse momentum in GeV (default `0`);
- `massMin`: minimum mass in GeV (default `20`);
- `PdgCode`, `StatusCode`, `Charge`: optional lists of allowed values (empty
  means any value);
- `Invert`: inverts the PDG/status/charge selection (default `false`).

A selected particle is kept only if it is the last copy in the decay chain,
meaning none of its descendants has the same PDG code.

For each selected particle, the module fills five output arrays. The mother and
daughter indices of the stored candidates are rewritten so that they point into
these arrays:

| Parameter | Default name | Content |
| --- | --- | --- |
| `OutputArray` | `bsmParticles` | The selected BSM particles. `M1`–`M2` index `MothersArray` and `D1`–`D2` index `DirectDaughtersArray` |
| `MothersArray` | `mothers` | Mothers of each BSM particle |
| `DirectDaughtersArray` | `directDaughters` | Direct daughters of each BSM particle |
| `FinalDaughtersArray` | `finalDaughters` | Stable (status 1) descendants of each BSM particle |
| `StableOthersArray` | `stableOthers` | All other stable particles in the event |

Example:

```tcl
module BSMFilter BSMFilter {
  set InputArray Delphes/allParticles
  set OutputArray bsmParticles
  set PTMin 0.0
  set massMin 20.0
  add PdgCode 1000022 -1000022
}
```

### SimpleCalorimeterTiming

`SimpleCalorimeterTiming` is a copy of `SimpleCalorimeter` with extra cuts for
displaced and delayed particles. The cuts apply to both particles and tracks:
any particle or track that fails them deposits no energy in the calorimeter.

| Parameter | Units | Default | Meaning |
| --- | --- | --- | --- |
| `TReadoutMin`, `TReadoutMax` | s | `0`, `-1` | Readout time window. The time is the delay compared with a particle travelling at the speed of light from the origin. The upper cut is applied only if `TReadoutMax > TReadoutMin` |
| `Radius`, `HalfLength` | m | `0`, `0` | Inner radius and half-length of the calorimeter. Particles inside this inner volume are rejected |
| `RadiusMax`, `HalfLengthMax` | m | `-1`, `-1` | Outer radius and half-length. Particles outside them are rejected. Each cut is applied only if its value is larger than the inner one |

The defaults accept everything, so the module then behaves like
`SimpleCalorimeter`. It has two other differences:

- When `Radius` and `HalfLength` are set, the tower position is placed on the
  inner surface of the calorimeter (barrel or endcap, chosen from the tower
  η). Otherwise the position is guessed from the particle positions, as in
  `SimpleCalorimeter`.
- The tower `NTimeHits` field is filled with the number of particles that
  deposited non-negligible energy in the tower.

Example (in addition to the usual `SimpleCalorimeter` parameters):

```tcl
module SimpleCalorimeterTiming ECal {
  ...
  set TReadoutMin 0.0
  set TReadoutMax 25.0e-9
  set Radius 1.29
  set HalfLength 3.0
  set RadiusMax 1.8
  set HalfLengthMax 3.5
}
```

## Changes to existing modules

### FastJetFinder

`FastJetFinder` has three new parameters:

| Parameter | Units | Default | Meaning |
| --- | --- | --- | --- |
| `MaxPVDist` | mm | `4.0` | A charged constituent counts towards the jet's `ChargedPTPV` if its production vertex is closer than this to the beam axis |
| `RemoveDispTracks` | | `false` | If true, charged inputs whose production vertex is farther than `MaxTrackRDV` from the beam axis are not clustered |
| `MaxTrackRDV` | mm | `2.0` | Displacement cut used by `RemoveDispTracks` |

Both use the transverse distance of the production vertex, `InitialPosition`,
from the beam axis. For tracks, `ParticlePropagator` stores the vertex in
`InitialPosition`; `Position` holds the calorimeter entry point.
Generator particles that were not propagated have `InitialPosition` = (0,0,0),
so in jets built from them every charged constituent counts as prompt.

Example:

```tcl
module FastJetFinder FastJetFinder {
  ...
  set MaxPVDist 4.0
  set RemoveDispTracks true
  set MaxTrackRDV 2.0
}
```

### TreeWriter

`TreeWriter` writes `Jet.ChargedPTPV` and the new `GenParticle` isolation
fields (see [Changes to output classes](#changes-to-output-classes)).

### Cross-section information in the output

`DelphesPythia8` and `DelphesPythia8Matched` store the following values as
`TParameter<double>` objects in the user info of the `Delphes` tree:
`nTried`, `nSelected`, `nAccepted` and `CrossSectionPB` (Pythia's generated
cross section, in pb). `DelphesPythia8Matched` also stores `nLHE`, `nVetoed`,
`CrossSectionMatchedPB` and `CrossSectionMatchedErrPB`. For MLM-matched
samples, use `CrossSectionMatchedPB`.

They can be read with, for example:

```python
tree = file.Get("Delphes")
xsec = tree.GetUserInfo().FindObject("CrossSectionPB").GetVal()
```

## New reader: DelphesPythia8Matched

```
DelphesPythia8Matched config_file pythia_card output_file [summary_file]
```

This reader runs Pythia8 with MadGraph MLM jet matching (`JetMatchingMadgraph`)
on an LHE file and passes the events straight to Delphes, so no HepMC file is
written to disk. It differs from `DelphesPythia8` as follows:

- `Check:abortIfVeto` is always on, so each call to `Pythia::next()` reads
  exactly one LHE event. This separates matching vetoes from real errors.
- `Main:numberOfEvents` is the number of **LHE events to read** (`-1` reads to
  the end of the file), not the number of accepted events. Together with
  `Beams:nSkipLHEFatInit`, this selects a fixed range of the LHE file, so
  several jobs can run in parallel on the same file.
- If `summary_file` is given, the following values are written to it:
  - event counts: skipped, read, accepted, vetoed and errors;
  - `JetMatching:qCut`;
  - the summed weights;
  - the matched cross section with its error;
  - the LHE and Pythia cross sections (all cross sections in pb).

The reader is built only when Pythia8 is available: with `make`, run
`HAS_PYTHIA8=true` or set `PYTHIA8`; with CMake, Pythia8 must be found.

## Changes to output classes

- `Candidate` and `Jet` have a new field, `ChargedPTPV`: the scalar sum of the
  pT of charged constituents close to the primary vertex. It defaults to `0`.
- `GenParticle` has new isolation fields, matching the ones in the
  reconstructed object classes: `IsolationVar`, `IsolationVarRhoCorr`,
  `SumPtCharged`, `SumPtNeutral`, `SumPtChargedPU` and `SumPt`.

`ChargedPTPV` is filled by `FastJetFinder` (see above).
The `GenParticle` isolation fields are filled only if an `Isolation` module
runs on the generator particles in your card; otherwise they stay at `-999`.
