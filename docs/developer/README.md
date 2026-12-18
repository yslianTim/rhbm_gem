# Developer Documentation

Use these guides when changing the codebase, validating a build, or working
with project internals.

## Build and repository workflow

- [Build and configuration](build-and-configuration.md) describes dependencies,
  active CMake options, build modes, and validation commands.
- [Development guidelines](development-guidelines.md) covers engineering rules,
  test labels, generated documentation, and repository checks.
- [Command architecture](architecture/command-architecture.md),
  [object architecture](architecture/object-architecture.md), and
  [data-object I/O architecture](architecture/dataobject-io-architecture.md)
  describe the main implementation boundaries.
- [Adding data-object operations](adding-dataobject-operations.md) and
  [adding a command](adding-a-command.md) provide implementation checklists.
- [Command developer notes](commands/README.md) indexes command-specific
  documentation.

## Joint Component Estimator

- [Production fitting](production-fitting.md) traces the command, initialization,
  qualification, and downstream fitting.

- [Runtime](joint-component-runtime.md) defines the Target model, observation
  domains, BCD updates and global qualification.
- [Numerics](joint-component-numerics.md) explains constrained A/C, Variable
  Projection and the bounded LM solve.
- [Stage Integration](joint-stage-integration.md) follows InitialStage
  initialization through Target publication, Halo reconstruction, peeling,
  Local and Group fitting, and persistence.

## Testing and release

- [Test organization](../../tests/README.md) describes default correctness
  tests and Joint validation.
- Read [release compliance](release-compliance.md) before preparing a source
  or binary release.

## Atomic feature modules

- [`src/core/features/`](/src/core/features/) provides local geometry, accepted
  Joint signal features, original map shell medians, canonical model response and MAD scaling. It builds
  in every configuration and uses the estimator's Joint state and reconstruction
  definitions.
- [`src/core/classifier/`](/src/core/classifier/) prepares prediction inputs,
  loads the fitted model and runs element classification. It uses the shared
  features and frozen preprocessing.
- Element prediction and model training are registered and executed under [`src/core/command/`](/src/core/command/).
- [Production element prediction](element-prediction.md) covers feature preparation,
  the fitted model, exact inference and output. [v13 acceptance](element-prediction-acceptance.md)
  records the adopted Robust Shell Contrast and the 9EVX nitrogen recall exception.
- [v12 voting neighborhood comparison](element-prediction-v12-knn.md) compares
  K = 15, 30, 50 and 100 on validation data and paired 9KAY perturbations.
