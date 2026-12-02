# How To Run

The mechanical equations, assumptions, event detector, fitting objective,
acceptance checks, and code diagrams are documented in [README.md](README.md).

## Files Required

Keep these files together:

~~~text
fitter.py
simulator.py
requirements.txt
README.md
HowToRun.md
.gitignore
~~~

Only fitter.py and simulator.py are Python application files. There is no
study.py in this version: its event-detection and comparison calculations
are incorporated into fitter.py.

No data, output, assets, literature, HPCC, or legacy-code folder is required
inside the repository. Inputs and results can be stored elsewhere, including
a selected OneDrive directory. The source CSV is never rewritten.

## Desktop Setup

The verification environment uses **Python 3.14.3**, **NumPy 2.4.6**,
**SciPy 1.17.1**, **Matplotlib 3.10.9**, and **Tk 8.6**.
The numerical packages are pinned in requirements.txt. Other combinations
have not been established by the verification described here.

### VS Code

1. Open the Actin-Keratin Model folder using **File > Open Folder**.
2. Install Microsoft's **Python** extension if it is not installed.
3. Use **Python: Select Interpreter** to select an environment containing
   the packages from requirements.txt.
4. To create a project environment through VS Code, use
   **Python: Create Environment**, choose **Venv**, select the base Python,
   and select requirements.txt when prompted to install dependencies.
5. Open fitter.py and select **Run Python File**.

A virtual environment is machine-local and must not be copied from another
computer or committed. A locally created .venv directory is ignored by Git;
it is not part of the distributed code.

Tkinter is provided by a Python installation with Tcl/Tk support, not by
requirements.txt. The standard Windows Python installer offers Tcl/Tk.
On Linux, the distribution's matching Python Tk package may need to be
installed separately. A graphical desktop is required for the pickers.
Terminal-only HPCC jobs use explicit paths instead.

### Optional Command-Line Installation

With the intended Python environment selected:

~~~bash
python -m pip install -r requirements.txt
~~~

This installs calculation libraries only. It does not launch a fit or
change the CSV.

## Normal GUI Run

1. Run fitter.py.
2. In **Choose experiment CSV**, select the original supported CSV wherever
   it is stored.
3. In **Choose fit output folder**, select an existing results directory
   anywhere on the machine.
4. Watch the terminal for cleaning progress, the current curve, detected
   branch counts, optimizer evaluations, and any rejected fits.

No path argument, branch-count setting, or configuration file is required.
Cancelling either picker stops the run before fitting starts.

After imports, startup explicitly reports the pending selection and chosen
paths. Numerical-library imports may take time on the first launch.
While the output-folder picker is pending, **fitting has not started**.
The dialogs have explicit Tk owners and temporary topmost-parent settings;
the program does not automatically control the VS Code window.

The defaults are stress fitting, rupture-parameter fitting, L=4, simulation
strain step 0.002, initial-stress subtraction, peak clipping, and an evaluation
budget of 300 per starting guess before permitted continuations. All retained
curves are processed separately. Progress is always enabled.

The evaluation budget is not a total run-time limit: multiple starting
guesses and the documented 10-times/25-times continuation budgets can require
substantially more work. The optimizer uses available CPU workers, so high
CPU use during a fit can be expected. CPU activity alone is not evidence of
successful fitting; use the progress and failure records.

## Input CSV Format

### Required Columns

The header must contain these **case-sensitive** column names:

| Column | Required contents |
| --- | --- |
| Exp | Experiment name identifying the loading protocol |
| SampleNumber | Sample identifier; preserved as text |
| TimeAdjusted | Numeric time in seconds |
| Strain | Engineering strain in percent: 10 means 10%, or 0.10 internally |
| Stress | Numeric stress requiring the experiment-name corrections below |

Column order is arbitrary. Extra columns such as TimeAdjustedBin are ignored.
A UTF-8 CSV, including a UTF-8 byte-order mark, is accepted. The delimiter is
a comma and ordinary CSV quoting is supported.

Each distinct pair of Exp and SampleNumber defines a separate trace.
A repeated sample number under another experiment name is not pooled with it.
The GUI accepts one source CSV per run; that CSV can contain many traces.

A **synthetic schema illustration**, not experimental measurements:

~~~csv
Exp,SampleNumber,TimeAdjusted,Strain,Stress
Control_60um_PVIgG,1,0.0,0.0,0.0
Control_60um_PVIgG,1,0.1,5.0,1.0
Control_60um_PVIgG,1,0.2,10.0,1.8
Control_60um_PVIgG,1,0.3,15.0,2.4
Control_60um_PVIgG,1,0.4,20.0,2.8
~~~

At least three usable retained measurements are required for a trace.
Event detection requires more: with L=4, at least nine unique strains are
needed for one slope center and eleven for three centers. The event extrema,
strain exclusion, and spacing tests can still produce no accepted events.
The minimum model then retains a spring and one initially active Maxwell.

### Supported Experiment Names and Loading Rate

The speed is read from the experiment name, not estimated from TimeAdjusted.

| Name or family | Speed interpretation | Stress divisor |
| --- | --- | --- |
| A name containing an explicit speed, for example Ctrl-60um-10um_s | Use the explicit speed | Determined separately by any Str0/Str1 label |
| Control_60um_PVIgG | Inherited protocol: 10 micrometres/s | 1 |
| PVIgG-60um-45ug-4h | Inherited protocol: 10 micrometres/s | 1 |
| Control/Ctrl/AK23 with an R replicate token and Str0 | Inherited protocol: 10 micrometres/s if no explicit speed | 5.774328 |
| Control/Ctrl/AK23 with an R replicate token and Str1 | Inherited protocol: 10 micrometres/s if no explicit speed | 18.73362 |

Examples include Control-R1-Str0, AK23-2ug-24h-R2-Str0, and
AK23-10ug-24h-R3-Str1. Matching for protocol interpretation is
case-insensitive; the original name is retained in saved results.
Explicit speeds in um_s, um/s, and um-s notation are supported, along with
the corresponding implemented micro-symbol spellings.

An unknown name without a recognized protocol or explicit speed raises an
error. Do not rename an experiment merely to force an assumed rate.
A protocol must be added explicitly in code if its loading rate is genuinely
different or not represented by the supported names.

The default strain rate is the interpreted speed divided by a configured
20 micrometre nucleus-to-nucleus distance. The 50/60 micrometre distance
appearing in some names is not used as that gauge length.

### Stress Correction and Processing State

A Str0 label divides source stress by 5.774328; Str1 divides it by 18.73362.
Names with neither label receive no divisor. Array labels are recognized
independently of treatment or whether a speed was explicit.

These constants reproduce the existing supplied experimental analysis.
They are not fitted and their calibration uncertainty is not inferred here.
Corrected stress must be compatible with the model's kPa-based parameters.

**Do not supply already corrected Str0/Str1 stresses under those names.**
They would be divided again. The program cannot infer prior processing
or unknown input units.

Missing, nonnumeric, and nonfinite measurement rows are skipped and reported.
Times are sorted and duplicate timestamps keep the first valid original row.
By default the first corrected stress is subtracted, then measurements after
the first stress maximum are removed. The source file remains unchanged.

TimeAdjusted is used for trace ordering and time-scale estimates. It does
not replace the protocol-derived constant strain rate with a pointwise
measured loading history.

### Formats Not Supported as Experimental Input

- Excel workbooks, TSV files, semicolon-delimited tables, and JSON curves.
- Wide CSVs with one sample per column.
- CSVs with different required header names unless an explicit conversion
  is made outside this program.
- Arbitrary loading/unloading histories treated as a constant-rate experiment.
- Fluorescence-only or intensity-only data.

Selecting a file through the GUI does not automatically convert its format.

## Results

The selected output folder is used directly. No branch-name directory is
added and no Git installation is required for analysis.

For each experiment, sample, and tested offset, results are grouped as:

~~~text
<selected output>/
    <experiment>/
        sample_<sample>/
            raw_data_plot.png
            L_4_branches_<total>/
                branch_counts.json
                detected_recruitment_strains.csv
                detected_break_strains.csv
                best_params.json
                fit_summary.csv
                optimizer_result.json
                fit_predictions.csv
                events.csv
                fit_plot.png
            L_optimization_errors.csv
            L_optimization_overlay.png
            L_optimization_error_by_strain.png
    L_4/
        dataset_error_summary.csv
        stress_error_by_strain.png
    L_optimization_error_summary.csv
    discretization_error_summary.csv
    boxplot_*.png
~~~

Only outputs applicable to successful fits are written. The single-experiment
stress_error_by_strain.png is replaced by the existing collection of
experiment-wise boxplots when several experiment names are present.
There can also be grouped study summaries under experiment_groups/.
Additional L values receive corresponding folders.

| File | Interpretation |
| --- | --- |
| branch_counts.json | Accepted detections, actin/keratin counts, spring, and allocation rule; written before optimization |
| detected_recruitment_strains.csv | Accepted keratin recruitment strains and detection evidence |
| detected_break_strains.csv | Experimental rupture targets, not simulated rupture events |
| best_params.json | Selected accepted parameter set, including explicit Maxwell branches |
| fit_summary.csv | Fitted parameter names, physical values, and least-squares cost |
| optimizer_result.json | Solver status, starting guess, evaluation counts, quality/failure diagnostics, and input_processing provenance |
| fit_predictions.csv | Experimental points and interpolated stress predictions, counterfactual Gamma, and simulator state summaries |
| events.csv | Simulated recruitment, rupture, and literal complete-failure strains |
| fit_plot.png | Experimental and simulated stress with event markers and total actin/keratin/spring counts |

raw_data_plot.png contains the **cleaned and corrected fitting input**, not an
unprocessed copy of the source CSV. Legend totals include paths that later
break or have not yet recruited.

The inherited active_branches_fit field is an activation counter and does
not remove previously ruptured branches. Use events and surviving-state
outputs when examining how many paths still carry load.

### Failed Fits and Reruns

A rejected or failed optimization writes fit_failure.json and fit_failure.csv
in its attempted L folder, with aggregated failed_L_optimization_fits.csv
records at sample and run level. The program continues to later fits.
The compatibility failed_discretization_fits.csv name is also retained.

No accepted candidate is represented as a successful fit merely because the
evaluation budget ended. The README specifies the acceptance gates.

Existing output directories are not cleared first. A successful rerun
overwrites matching output filenames. Older successful files or failure
records can remain from an earlier attempt, and different detected branch
counts create different folders. Use a new empty output folder for a distinct
run when stale files would be ambiguous.

## Optional JSON Parameter Seed

A JSON file can provide starting spring, fracture, simulation, and Maxwell
parameters. It is not experimental-curve input and is not required for GUI
operation.

~~~json
{
  "elastic": {"K0": 2.0},
  "fracture": {"k0": 1.7e-9, "sigma_c": 3.5},
  "simulation": {"seed": 1},
  "branches": [
    {"K": 6.0, "eta": 20.0, "slack_strain": 0.0,
     "k0": 1.7e-9, "sigma_c": 3.5},
    {"K": 30.0, "eta": 30.0, "slack_strain": 0.2,
     "k0": 1.7e-9, "sigma_c": 3.5}
  ]
}
~~~

For fitting, supplied branch values seed group stiffness/viscosity and
rupture guesses. They **do not override event-detected branch counts or
recruitment strains**. An absent branch list starts empty, not with 1,000
generated paths. With only global fracture values supplied, those values
seed newly created Maxwell rupture parameters as described in README.

A saved best_params.json contains the fitted branch list and can instead
be passed to the standalone simulator for forward evaluation of that model.

## Command-Line and HPCC Operation

The following commands are optional alternatives to the desktop GUI.
The quoted paths are placeholders for actual input/output locations.

### Explicit Paths Without Pickers

~~~bash
python fitter.py "/full/path/HaCaT_7Jun_HighStrain.csv" --output-dir "/full/path/results"
~~~

Either omitted path still opens its corresponding picker. Both explicit
paths are required in a terminal-only compute job.

### Select One Curve or Compare Detection Offsets

~~~bash
python fitter.py --only-exp Control-R1-Str0 --only-sample-number 1
python fitter.py --L-values 2,4,6,8
~~~

These local forms still open both pickers. Every supplied L gets independent
event detection, branch construction, and fitting. No optimizer selects a
best L continuously.

### Available Analysis Arguments

| Argument | Default or effect |
| --- | --- |
| csv | Optional input path; missing path opens input picker |
| --output-dir | Missing argument opens output-folder picker |
| --config | Optional JSON starting parameter file |
| --L-values | 4; comma-separated positive measured-point offsets |
| --nucleus-distance-um | 20; model gauge length in micrometres |
| --d-eps | 0.002; simulation strain-grid step |
| --max-nfev | 300 per initial starting guess; documented retries can extend it |
| --min_eval / --min-eval | 5; minimum percent of budget before stagnation stopping, also subject to five evaluations per fitted variable |
| --max-traces | Optional first N cleaned traces |
| --only-exp | Exact Exp filter |
| --only-sample-number | Exact SampleNumber filter |
| --fit-target | stress; gamma is a diagnostic intact-path target without the default stress-fit residual/acceptance set |
| --fit-fracture | Already the stress-fit default; retained compatibility argument |
| --no-fit-fracture | Fix starting rupture values during a stress fit |
| --no-zero-stress | Disable baseline subtraction |
| --no-clip-to-peak | Retain post-peak measurements |
| --help | List arguments without opening a picker |

No recruited-branches or progress-off option is exposed.

### SLURM Example

Place the job file outside the repository, at a location appropriate for the
cluster. Paths, allocated resources, and environment activation are
site-specific. This is a template, not a claim of tested access to a cluster:

~~~bash
#!/bin/bash
#SBATCH --job-name=actin
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/full/path/logs/actin%j.out

cd "/full/path/Actin-Keratin Model"
source "/full/path/environment/bin/activate"
python -u fitter.py "/full/path/HaCaT_7Jun_HighStrain.csv" \
  --output-dir "/full/path/results"
~~~

The log directory must exist before job submission. Progress and failure
messages are written to the specified job log; -u makes redirected Python
output unbuffered and is not a progress-off control.

Worker count is read from SLURM_CPUS_PER_TASK, PBS_NP, or NSLOTS when
available, otherwise CPU affinity or CPU count. Local and HPCC numerical
behavior must still be checked for the actual installed environment.

## Standalone Simulator

This is an advanced forward calculation, not a second fitter. It has no
experimental CSV picker. To evaluate a saved fitted model:

~~~bash
python simulator.py --config "/full/path/best_params.json" \
  --output-dir "/full/path/simulation"
~~~

Its optional arguments are --config, --output-dir, --strain-rate, --eps-max,
--d-eps, --seed, and --mode (mean-field or discrete).

The default strain rate is 0.5 per second. The fitted CSV's strain rate is
recorded in optimizer_result.json; it is not stored as a ModelParameters
field in best_params.json. Supply the recorded rate when it differs:

~~~bash
python simulator.py --config "/full/path/best_params.json" \
  --output-dir "/full/path/simulation" --strain-rate 0.1
~~~

Without a config, the standalone simulator retains its historical generated
demonstration branch list. That route is not used by the combined fitter.
Its discrete mode is a per-step Bernoulli approximation, not exact
continuous-time stochastic simulation.

## Troubleshooting

| Observation | Check |
| --- | --- |
| Nothing after CSV selection | Look for Choose fit output folder and the explicit waiting message; fitting has not started yet |
| No graphical display / Tk error | Use a desktop Python with Tk, or provide both paths for headless operation |
| Invalid argument with quotes inside the filename | This is a launcher quotation problem; verify the interpreter is given the filename without literal embedded quote characters |
| VS Code Run Python File repeats the known Python Environments double-quoting issue | Use Run > Start Debugging > Python Debugger > Python File, or set python.useEnvironmentsExtension to false in workspace settings; this is IDE configuration, not a data/model adjustment |
| Missing CSV columns | Match the required header names exactly |
| Cannot parse displacement rate | Check the real protocol name and explicit speed; do not invent a rate |
| Apparently very small Str0/Str1 stress | Check whether the input was already divided before selecting it |
| No accepted fit / many retries | Read fit_failure.json and the current acceptance diagnostics; increasing a budget does not guarantee an acceptable model |
| Runtime numerical warnings | Inspect the recorded failure and parameter scales; warnings are not proof of a valid fitted result |
| More paths in a legend than visible markers | Legends show the complete constructed model, including broken and unrecruited paths |
| Different results after changing seed, library versions, or strain step | These are distinct numerical experiments; record the changes rather than treating them as identical runs |

No real desktop windows are opened during automated mocked-dialog tests.
Such tests verify argument wiring and cleanup, not actual display stacking
on every operating system.

## Verification Scope

The consolidation was checked against the source working version on
2026-12-02:

- 35 previous tests were adapted to the single-module arrangement and six
  consolidation-specific tests were added; all 41 passed.
- Source-structure comparisons confirmed that retained fitting functions,
  detector functions, and simulator mechanical methods were unchanged.
- Normal, partial-JSON, and full-JSON fitting startup paths were checked
  with the legacy branch generator set to raise an error if called.
- Default constructed parameters and their residual vectors matched the
  preceding implementation exactly. The documented partial-JSON seed case
  is an explicit initialization change.
- A small real optimization was exercised with two workers. Export tests
  also used synthetic optimizer results; those are file-writing checks,
  not evidence of experimental fit quality.
- All 88 curves from the original HaCaT high-strain CSV produced identical
  corrected arrays before and after consolidation. Its checksum was unchanged.
- All six Mermaid diagrams rendered, and 282 displayed plus 268 inline
  mathematical expressions passed local syntax checks with network access
  disabled. The diagram layouts were inspected.

These checks are not a complete refit of the experimental dataset, a
parameter-identifiability analysis, or proof of real dialog stacking on
every operating system. GUI calls were mocked to avoid interrupting the
desktop. Verification scripts and temporary previews are not runtime
dependencies and are not placed in this minimal repository.

## Reading the Documentation

README.md uses LaTeX mathematics and Mermaid diagrams directly in Markdown;
no image folder is required. Use GitHub's rendered Markdown or a local
preview with support for both. A raw text editor shows the equation and
diagram source rather than the rendered figures.

## Documentation and Software References

- [Mechanical derivations and implementation assumptions](README.md)
- [Python virtual environments](https://docs.python.org/3/library/venv.html)
- [Python Tkinter file dialogs](https://docs.python.org/3/library/dialog.html#native-load-save-dialogs)
- [SciPy least_squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html)
- [VS Code Python launcher quotation issue](https://github.com/microsoft/vscode-python/issues/26274)
- [GitHub Mermaid diagrams](https://docs.github.com/en/get-started/writing-on-github/working-with-advanced-formatting/creating-diagrams)
