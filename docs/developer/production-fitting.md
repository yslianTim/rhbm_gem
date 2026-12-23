# Production fitting

`potential_joint` runs the Joint Component Estimator. It consumes stored voxel
Map Values and atomic geometry. With `--simulation true`, the command verifies
the [simulation record](commands/potential_joint.md#joint-component-workflow),
stores the blurring width as model metadata and skips map normalization.
The solver uses neither this width nor per-atom simulation truth.

1. Prepare the selected non-hydrogen Output Targets, check the model and map
   fingerprints, and build the fixed Original Domain. Select up to one
   Buffer Target and exclude rows supported by the remaining External Halos.
2. **InitialStage** obtains Sampling Values by Tricubic interpolation of Map Values
   on deterministic spheres and fits native OLS/MDPDE estimates that supply initial widths.
3. **JointStage** uses Original-grid voxel observations read directly from
   `MapObject::GetMapValue()`, without interpolation. It calibrates the global
   width bound using qualified Output donors and partitions the Fitting Targets by
   structural component. Gauss–Seidel block
   coordinate descent uses constrained A/C variable projection and bounded
   active-set LM for width updates. The stage verifies global practical convergence,
   endpoint feasibility, and independent replay, and records Local Conditioning
   and Target Point Quality. It publishes both fitting roles when qualified
   and saves initialization and convergence diagnostics in all cases.
4. **potential_rhbm** verifies the parent, annotated model and saved grid. It
   reconstructs Halo profiles, peels the Original grid, corrects charge
   and fits Post-Joint Local MDPDE for Output Targets.
5. **GroupingStage** uses eligible Post-Joint Local results for group alpha
   training, group MDPDE, and WEB posterior inference.
6. Publish annotations and derived RHBM results in a separate database.
   Read them with the [matching Joint run](architecture/dataobject-io-architecture.md#paired-read).

After step 3, [qscore](commands/qscore.md) can independently compute Standard
and Joint-Peeled QScores from the certified snapshot and original map.

The CLI and Python use the same public Command API. Installed C++ consumers
can run all three commands through `CommandSystem.hpp` and `CommandTypes.hpp`.
The workflow and standalone Gaussian fitting routines live in the private
`src/core/estimator/` module. Map sampling and shared interpolation live in
`src/core/sampling/`.

`JointAnalysisResult`, the analysis views and editor, and the Gaussian and Joint
result types are part of the installed data API. Atom-local views expose
published points through `GetInitialStageModel()` and `GetJointStageModel()`.
Native InitialStage diagnostics are available through
`GetInitialStageGaussianResult()`.

`GetSelectedSamplingEntries()` supplies selected interpolated InitialStage
samples; `GetSamplingEntriesView()` exposes all stored Sampling Entries by const
reference, retaining unselected points. `GetPeeledObservationEntries()` instead
projects available Original-grid peeled observations without interpolation.
Its shared response container serves plotting and series helpers;
`GetPostFitPeeling()` retains complete voxel identity, unavailable reasons and
provenance. The atom painter explicitly selects `DistanceResponseSource::AllSampling`
and `DistanceResponseSource::PeeledObservation` to plot the two series with
distance as X and response as Y.

The [command contract](commands/potential_joint.md) defines input, selection,
and outcome semantics. [Runtime](joint-component-runtime.md) and
[Numerics](joint-component-numerics.md) specify the solver and qualification.
[Stage Integration](joint-stage-integration.md) specifies InitialStage and
downstream data ownership.

Map Value always refers to the current stored voxel value, including a normalized
map. Sampling Value always refers to an interpolation output. Observations and
responses are neutral solver/container terms; peeled responses, model predictions,
charge contributions and residuals retain their specific derived-value names.
