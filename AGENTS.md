# Agent instructions

Wflow is a distributed hydrological modelling framework written in Julia (≥ 1.10).
A model is a TOML config that refers to NetCDF files with static maps, forcing and (warm start) states; results are written to NetCDF and CSV files.
It runs as a Julia package, a compiled CLI, or through BMI (also via a ZMQ server).
See the user and developer docs in `docs/`, published at https://deltares.github.io/Wflow.jl/.

## Repository layout

- `Wflow/`: Julia package `Wflow`, with source in `Wflow/src` and tests in `Wflow/test`.
- `server/`: ZMQ-based BMI server `WflowServer`.
- `build/`: scripts to build and test the `wflow_cli` binary.
- `docs/`: Quarto docs, aimed at hydrologists; Julia code blocks execute using `docs/docs_utils.jl`.
- `utils/`: development environments and scripts (formatting, linting, parameter export).

## Commands

Use the [Pixi](https://pixi.sh) tasks from `pixi.toml` rather than calling tools directly:

```sh
pixi run install               # set up the developer tools (prek hooks)
pixi run instantiate-julia     # instantiate the Julia workspace
pixi run download-test-data    # fetch the DVC-tracked test data into Wflow/test/data/input
pixi run test-wflow-cov        # Wflow tests (with coverage and bounds checking)
pixi run test-wflow-server     # WflowServer tests
pixi run test-wflow-cli        # build and test the CLI binary
pixi run check                 # formatting and linting hooks (prek)
pixi run lint                  # Julia static analysis (LintApp.jl, JuliaLint.toml)
pixi run quarto-preview        # preview the docs
```

To run a subset of the Wflow tests, filtered by test item name (such as the unit tests):

```sh
pixi run julia --project=Wflow -e 'using Pkg; Pkg.test(test_args=[\"unit\"])'
```

In Windows PowerShell, use outer single quotes with inner escaped double quotes (`\"`) as above; nested double quotes, triple quotes and `raw""` strings don't work reliably.

The first Julia run in a fresh process spends minutes compiling; that is not a hang.
A fresh git worktree does not contain the test data: run `pixi run download-test-data`, or symlink `Wflow/test/data/input` from the main checkout (the path is gitignored).

## Conventions

- Tests are `@testitem`s run with TestItemRunner (not `@testset`); unit test names start with `"unit: "`. Integration tests initialize a model, run one or two timesteps and compare values with `≈`. Aqua checks code quality.
- The root `Project.toml` is a Julia workspace that shares one Manifest between `Wflow` (the package, `--project=Wflow`), `docs`, `server`, `build/*` and `utils/*`.
- Reuse the internal systems rather than reimplementing them: units (`units.jl`), standard name metadata (`standard_name/`), the typed config (`config_*.jl`), NetCDF I/O (`io.jl`), `threaded_foreach` and the numeric helpers in `utils.jl`.
- Avoid heap allocations at simulation time: allocate memory at model initialization and compute in place.
- Avoid type instabilities in the simulation code; Wflow targets static compilation.
- Prefer immutable structs, updated with `@reset` from Accessors.jl. Give struct fields default values constructed from earlier fields (`@kwdef`), rather than writing separate constructor functions.
- Use multiple dispatch with precise argument types. Pass structs and unpack them only at the lowest level; don't wrap arguments in `NamedTuple`s.
- Name iteration variables descriptively (`*_idx`), not with single symbols.
- Docstrings of computational code give the units of variables when the structs don't make them clear.
- Keep non-executed example code in the docs in sync with the source.
- User-facing changes get an entry in `docs/changelog.qmd`.
- Comments explain why, not what.
- Keep this file up to date when changes make it outdated.

## Issues and pull requests

Issues and PRs are on https://github.com/Deltares/Wflow.jl and planned on the [Team Hydro Core board](https://github.com/orgs/Deltares/projects/138/views/3).

- Before you start, find or create the issue and run `pixi run issue-status <number>`, so others can see what you work on. It assigns the issue to the person you work for and puts it "In progress" in the current iteration. If it says someone else is assigned, or that `gh` lacks the `project` scope, ask the person you work for.
- A new issue says in one line where it came from, such as a review or a failing model.
- Label the issues and PRs you create with the areas they touch (`--label`, see `gh label list`), such as `hydrology`, `routing`, `sediment`, `computing`, `coupling`, `documentation` or `developer-experience`. Issues also get a type (`--type` `Bug`, `Feature` or `Task`).
- Always open PRs as drafts (`gh pr create --draft`) that say `Closes #<number>`; the person you work for marks them ready and runs `pixi run issue-status <number> Review`. Closing the issue moves it to "Done".
- Issues, PR descriptions, comments and reviews start with a concise version that says the details are folded below. They end with a line that says an agent wrote them, as GitHub shows them under the name of the person you work for:

  ```md
  <details>
  <summary>▶ Click to expand: full details</summary>

  ...
  </details>

  🤖 Generated with <agent>
  ```

- Leave out what only mattered during the session, such as local paths, branch names and dead ends.
