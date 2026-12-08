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
Workbook filtering additionally uses **openpyxl 3.1.5**, now included in
requirements.txt. It is imported only when a filtering workbook is selected;
ordinary CSV fitting does not depend on reading or locating a workbook.
The packages are pinned in requirements.txt. Other combinations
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

For this local installation, the ignored .vscode/launch.json entry named
**Fitter** explicitly selects .venv/Scripts/python.exe. Select **Fitter**
in Run and Debug and press **F5**. The local .vscode/settings.json also
disables the Python Environments extension integration for the reproduced
nested-filename-quotation launch problem. This setting takes effect after
a user-initiated **Developer: Reload Window**. No window is reloaded by
the fitter. A previously selected interpreter can still need an explicit
**Python: Select Interpreter** selection; defaultInterpreterPath alone
does not override that selection.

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
4. After the CSV is read, use **Choose experiments** to select cell lines,
   treatments, dosages, displacement rates, and optionally durations,
   displacements, and dates. Each field has its own tab of checkboxes.
   All initially loaded condition values start selected. Multiple checked
   values in one field are alternatives; selections across fields are
   combined. **Add CSV files** can load further conditions into the same run.
5. Leave **Filter using video workbook** off for an unfiltered run, or enable
   it and choose the filtering workbook. Select classifications as described
   below, inspect the selected-curve count and inclusion/exclusion table,
   then select **Fit selected curves**.
6. Watch the terminal for cleaning progress, the current curve, detected
   branch counts, optimizer evaluations, and any rejected fits.

No path argument, branch-count setting, or configuration file is required.
Cancelling either initial picker or closing/cancelling the experiment window
stops before fitting starts. Cancelling workbook selection leaves fitting
disabled until a workbook is chosen or filtering is turned off.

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

Only the main process prints optimizer progress. With parallel numerical
derivatives, worker evaluations are not included in that counter. Each
starting guess prints its name and its acceptance or rejection reason.
The machine-precision step-size guard can end a numerically stalled start
before its evaluation budget; it does not bypass the fit-quality checks.

The local Model Fitting folder, including PVIGG 12-2-26 results, is ignored
by Git. Neither it nor local .venv/.vscode files belong in a commit.

## Input CSV Format

Two explicit schemas are supported. Their column names are case-sensitive;
the program does not infer unknown formats or units from numerical ranges.

### Condition-Column CSV

The combined processed-video CSV is accepted directly, without conversion
or alteration. It must contain all of these columns:

| Column | Required contents |
| --- | --- |
| Overall SampleNumber | Positive integer identifier, retained in output sample names |
| Date SampleNumber | Positive integer identifier within the experiment date; video number plus one |
| Time | Numeric time in seconds |
| Strain | Engineering strain in percent; 300 becomes 3.0 internally |
| Stress | Already processed stress in kPa, without a further Str0/Str1 divisor |
| CellLine | Cell-line label |
| Treatment | Treatment label, including Control when applicable |
| Dosage | Dosage label, for example 45ug_ml; may be blank if unspecified |
| Duration | Exposure duration, for example 4h; may be blank if unspecified |
| Displacement | Stretch-distance label, for example 60um; not the gauge length |
| Displacement Rate | Explicit speed, for example 10um_s or 10um/s |
| Date | MM-DD-YY, MM-DD-YYYY, or YYYY-MM-DD |

Dates with the month first are interpreted consistently with the supplied
workbook: **03-06-24 means March 6, 2024**. Day-first dates are not guessed.
Condition metadata must be consistent within each curve. Samples are grouped
by all condition columns, date, and sample identity, not by row proximity.
Overall and date-specific sample identifiers are distinct: the former names
outputs, while only the latter is used to match workbook videos.

A readable experiment identifier is constructed from the seven condition
values in table order. The original values and both sample identifiers are
saved in input-processing provenance. Comparison groups retain cell line,
treatment, dosage, duration, displacement, and rate; dates remain distinct
for individual fitting but are not separate comparison groups.

Strain conversion, baseline subtraction, timestamp handling, and default
peak clipping are the same as for the legacy reader below. A legacy stress
calibration is **not** inferred from the date, treatment, or workbook tab.
The stress unit and processing state are explicit input assumptions, not
something the reader can establish from a CSV header alone.

### Legacy Experiment-Name CSV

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
Each CSV can contain many traces. Additional CSVs can be loaded in the
experiment-selection window. Duplicate output identities are rejected rather
than overwritten or counted twice. Legacy files expose their experiment
names for selection; absent condition metadata is marked Unspecified, not
inferred from arbitrary names. Workbook video filtering requires the
condition-column format and is not available for legacy files.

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

### Legacy Experiment Names and Loading Rate

For legacy CSVs, speed is read from the experiment name, not estimated from
TimeAdjusted. Condition-column CSVs use Displacement Rate directly.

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

### Legacy Stress Correction and Common Processing

In legacy CSVs, a Str0 label divides source stress by 5.774328; Str1 divides it by 18.73362.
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

TimeAdjusted (legacy) or Time (condition-column input) is used for trace ordering and time-scale estimates. It does
not replace the protocol-derived constant strain rate with a pointwise
measured loading history.

### Formats Not Supported as Experimental Input

- Excel workbooks as curve input, TSV files, semicolon-delimited tables, and JSON curves.
- Wide CSVs with one sample per column.
- CSVs with different required header names unless an explicit conversion
  is made outside this program.
- Arbitrary loading/unloading histories treated as a constant-rate experiment.
- Fluorescence-only or intensity-only data.

Selecting a file through the GUI does not automatically convert its format.

## Optional Video Filtering

**Filter using video workbook** is off by default. With it off, no workbook
is required or consulted; classification and rupture settings are disabled
and ignored. The existing fitter still assumes rupture near the retained
peak, so filter-off operation does not make it a censored-failure model for
videos that did not rupture.

Enabling filtering activates classification checkboxes **1, 2, 3, 4, 5, N/A**.
Only **1** starts checked. **Ruptured videos** starts checked. Nonruptured
videos and videos with unknown rupture status are excluded entirely while
filtering is enabled: they are not fitted, plotted, or included in comparison
statistics. Clearing Ruptured videos selects no curves; it does not switch
to nonruptured fitting. A literal N/A classification is selectable; an empty
classification is missing information, not N/A.

The workbook is read as saved, with no edits or formula evaluation. Each tab
has a title such as **03-06-24 PVIgG 4h 45ug_ml** or
**05-07-24 Control 50um 10um_s**, and a first-row header containing:

| Workbook column | Contents |
| --- | --- |
| Video Number | Nonnegative integer, starting at zero |
| Classification | 1-5 or literal N/A; blank means missing |
| Rupture? | Excel TRUE/FALSE; explicit true/false, yes/no, or 1/0 text is also accepted |

The matching rule is **Date SampleNumber = Video Number + 1**, together
with the date and every treatment/dose/duration/displacement/rate value
actually stated in the tab title. Overall SampleNumber is never used for
this offset. Metadata omitted from a tab title is not invented. Whitespace,
case, micro-symbol spellings, and slash/underscore separators are normalized
for matching; concentrations and time units are not numerically converted.

A missing match excludes the curve and records the reason. Multiple matches,
or one workbook row mapping to several selected experimental conditions,
block fitting until the selection is unambiguous. Choose a single condition
or supply more specific workbook metadata; the program does not guess.
Entirely blank worksheet rows are skipped without shifting video identities.
Unsupported sheet-title tokens or invalid values are reported explicitly.

The supplied PVIgG CSV contains only one experimental condition and 13 curves.
With the supplied workbook, the initial class-1/ruptured selection retains
**date-specific samples 3, 4, 6, 8, 10, and 13**. This is a check of selection
and indexing, not a statement about fit quality or validation of the classes.
Load additional condition CSVs with Add CSV files to compare other groups.

On Windows the reader supports a workbook open in Excel if its file-sharing
permissions allow read access. Only saved cells are read; unsaved changes
in Excel are unavailable. An inaccessible or partially saved workbook raises
an error; filtering is never silently switched off.

## Results

The selected output folder is used directly, without a Git branch prefix.
The default single-L run uses one folder per curve, as in the old fitter:

~~~text
<selected output>/
    run.json
    selection_audit.csv
    study_summary.csv
    dataset_error_summary.csv
    failed_fits.csv                  # when a failure is recorded
    boxplot_*.png
    stress_error_by_strain.png       # one experiment
    <experiment>__sample_<sample>/
        fit.json
        detected_recruitment_strains.csv
        detected_break_strains.csv
        raw_data_plot.png
        fit_summary.csv
        fit_predictions.csv
        events.csv
        fit_plot.png
        L_optimization_overlay.png
        L_optimization_error_by_strain.png
~~~

There is **one JSON record per fit**, fit.json, instead of separate
parameter, optimizer, branch-count, and failure JSON files. The run-level
run.json contains common selections, workbook provenance, settings, and
fit-record paths with accepted/rejected/error counts.

For several explicitly requested L values, each curve folder contains
L_4/, L_8/, or the other requested values. Branch counts stay in the record
and legend, not the folder name. Curve overlays and
L_optimization_errors.csv remain at curve level. The original fitter's
dataset-error reports are separated by L only for these multi-L runs.
The study's L-comparison boxplots remain available for multi-L studies.

| File | Interpretation |
| --- | --- |
| run.json | Condition/filter settings, workbook path and checksum, selection audit, numerical settings, fit-record paths, and status counts |
| selection_audit.csv | Inclusion/exclusion decisions and matched workbook sheet, row, video, classification, and rupture annotation |
| fit.json | Model parameters plus fit_result: status, branch counts, detections, optimizer diagnostics, metrics, processing provenance, and failures |
| study_summary.csv | Accepted curves' L values, branch counts, R squared, stress errors, and fitting time |
| dataset_error_summary.csv | The original fitter's absolute/percentage errors and errors at specified fractions of measured peak stress |
| failed_fits.csv | One run-level table of rejected fits and execution/export errors |
| detected_recruitment_strains.csv | Accepted measured recruitment events and their evidence |
| detected_break_strains.csv | Measured rupture targets, not simulated rupture events |
| fit_summary.csv | Fitted parameter names, values, and least-squares cost |
| fit_predictions.csv | Retained measurements, model predictions, counterfactual Gamma, and state summaries |
| events.csv | Simulated activation, rupture, and complete-failure strains |
| fit_plot.png | L-study single-axis stress-strain plot with measured points, model curve, activation/rupture lines, complete-failure marker, and model counts |

raw_data_plot.png contains the **cleaned and corrected fitting input**,
not an unprocessed source file. Every retained measurement is plotted.
The fit figure uses the L-study's 12-by-5-inch single-axis layout,
Times New Roman text, black measured points, red model curve, pale dashed
activation and rupture lines on that same axis, blue complete-failure
marker, and in-axis legend. The previously introduced event-strip layout
was removed; it was not the L-study format. The label additions are
explicit strain/stress units and the requested actin/keratin counts.
Overlays retain the L-study comparison colours and show every requested
L value. R squared is recorded in the summary, not added to the old figure.

Model counts include broken and not-yet-recruited paths. Maxwell activation
markers include initially active paths at zero strain. The inherited
active_branches_fit field counts activations without subtracting later
ruptures; surviving-state columns and events describe load-path survival.

### Combined Fit Record

Accepted fit.json files preserve the existing top-level model keys:
elastic, branches, fracture, and simulation. Additional information is
stored under fit_result. The standalone simulator can load an accepted
record directly without extracting another parameter file.

The saved simulation.d_eps and simulation.eps_max are the grid settings
actually used for the accepted prediction. The seed object's prior
simulation settings remain under fit_result.parameter_file_simulation.
The prescribed strain rate remains under fit_result.strain_rate, because
it is not a field of ModelParameters.

fit_result.accepted means that the model passed the existing fit checks.
The optimizer's success flag is separate and does not establish fit
acceptance. Undefined diagnostic numbers are JSON null, not zero.
Non-finite model parameters are rejected rather than converted.

### Failed Fits and Reruns

fit.json is written before optimization with status fitting and the
detected events/counts. It is replaced atomically with an accepted,
rejected, error, or export_error record. A rejected record has no
accepted model and cannot be loaded as simulator parameters.

export_error means fitting returned an accepted model but a subsequent
output operation failed. The combined record retains the model and
error details. The run continues to later curves.

Existing directories are not cleared or silently reorganized. Matching
generated filenames are overwritten on rerun; use an empty folder for a
separate run. Old-format result files remain readable and are not
automatically deleted.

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

A saved accepted fit.json contains the fitted branch list and can be
passed directly to the standalone simulator. Existing best_params.json
parameter files remain supported. Rejected/in-progress fit records are
not parameter seeds.

## Command-Line and HPCC Operation

The following commands are optional alternatives to the desktop GUI.
The quoted paths are placeholders for actual input/output locations.

### Explicit Paths Without Pickers

~~~bash
python fitter.py "/full/path/HaCaT_7Jun_HighStrain.csv" --output-dir "/full/path/results"
~~~

Either omitted path still opens its corresponding picker. Both explicit
paths are required in a terminal-only compute job. Supplying both paths
also skips the experiment-selection window and uses all curves admitted by
the explicit trace arguments, with video filtering off. The interactive
condition/workbook controls are for desktop runs; no workbook is silently
discovered or applied to a headless job.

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
python simulator.py --config "/full/path/fit.json" \
  --output-dir "/full/path/simulation"
~~~

Its optional arguments are --config, --output-dir, --strain-rate, --eps-max,
--d-eps, --seed, and --mode (mean-field or discrete).

The default strain rate is 0.5 per second. The fitted CSV's strain rate is
recorded in fit_result.strain_rate inside fit.json; it is not a
ModelParameters field and is not selected automatically by the simulator.
Supply that recorded rate when it differs:

~~~bash
python simulator.py --config "/full/path/fit.json" \
  --output-dir "/full/path/simulation" --strain-rate 0.1
~~~

Legacy best_params.json files remain supported. Their recorded rate is
in the adjacent optimizer_result.json. Rejected or unfinished fit.json
records are not valid simulator configurations.

Without a config, the standalone simulator retains its historical generated
demonstration branch list. That route is not used by the combined fitter.
Its discrete mode is a per-step Bernoulli approximation, not exact
continuous-time stochastic simulation.

## Troubleshooting

| Observation | Check |
| --- | --- |
| Nothing after CSV selection | Look for Choose fit output folder and the explicit waiting message; fitting has not started yet |
| Waiting after cleaning | Complete Choose experiments and select Fit selected curves; no optimization starts before acceptance |
| No curves selected with filtering on | Check the class choices, Ruptured videos, and the selection table; missing or nonruptured records are excluded |
| Multiple workbook matches | Select a single experiment context or resolve duplicate annotations; no ambiguous row is chosen automatically |
| Cannot read workbook | Install updated requirements, select a saved XLSX with supported titles/headers, and check read access |
| No graphical display / Tk error | Use a desktop Python with Tk, or provide both paths for headless operation |
| Invalid argument with quotes inside the filename | This is a launcher quotation problem; verify the interpreter is given the filename without literal embedded quote characters |
| VS Code Run Python File repeats the known Python Environments double-quoting issue | Use Run > Start Debugging > Python Debugger > Python File, or set python.useEnvironmentsExtension to false in workspace settings; this is IDE configuration, not a data/model adjustment |
| Missing CSV columns | Match the required header names exactly |
| Cannot parse displacement rate | Check the real protocol name and explicit speed; do not invent a rate |
| Apparently very small Str0/Str1 stress | Check whether the input was already divided before selecting it |
| No accepted fit / many retries | Read fit_result.failure and the acceptance diagnostics in fit.json; increasing a budget does not guarantee an acceptable model |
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
- The initial check rendered six top-level Mermaid diagrams and checked 282
  displayed plus 268 inline expressions with network access disabled. It did
  not include the three additional diagrams embedded in the detailed
  derivations; this was not a complete diagram-validation check.

These checks are not a complete refit of the experimental dataset, a
parameter-identifiability analysis, or proof of real dialog stacking on
every operating system. GUI calls were mocked to avoid interrupting the
desktop. Verification scripts and temporary previews are not runtime
dependencies and are not placed in this minimal repository.

The subsequent condition-column/video-filter extension was checked against
the actual supplied CSV and saved workbook: the 41 existing checks and 21
additional checks passed. Checks cover the 13-curve read,
exact retained numerical arrays, the six default-filtered sample identities,
the date-local video offset, nonrupture exclusion with every class selected,
missing/ambiguous matches, literal N/A versus missing values, boolean parsing,
and GUI defaults/toggles/cancellation using mocked widgets. The original
fitting/detection/residual/acceptance implementations and simulator mechanics
were compared structurally to the preceding commit. The supplied CSV and
workbook checksums were checked unchanged. No production refit or real GUI
window was started during this verification.

## Reading the Documentation

### Subsequent Debugging Verification

The subsequent debugging passed 73 automated tests, including 101
full-output simulator comparisons and 390 exactly equal residual-vector
comparisons against the committed calculation. These checks establish
implementation consistency, not physical validity or parameter
identifiability.

Real-data verification was restricted to the supplied workbook's
ruptured=true records with the default classification-1 selection.
The six selected curves were processed: samples 3 and 13 passed the
existing fit-quality checks; samples 4, 6, 8, and 10 were rejected for fit
quality. The latter are not presented as successful fits.
A separate current-code regression run repeated sample 13 successfully.
All GUI selections in these automated runs were supplied programmatically;
no real picker or experiment window was opened.

The original CSV and workbook checksums remained unchanged. The unfiltered
batch was stopped at the user's request and is excluded from the final
verification. The 5% event cutoff and early-response fitting rules remain
unchanged.

The latest local reporting audit passed **86 automated tests**, including
the preceding numerical comparisons. Added tests check the consolidated
JSON records, atomic replacement, accepted-model reloads, rejected-record
refusal, UTF-8 exports, single-/multi-L output paths, and preservation of
accepted models after an export failure. Plot tests compare data and event
coordinates and the single-axis layout directly with the historical
L-study plotting function. Reporting tests replay stored results and do
not constitute new experimental fits. The application equations and
detector/optimizer definitions were structurally compared before and after
the reporting changes. HPCC was not tested or modified in this audit.

All nine Mermaid diagrams rendered with local offline tools; 296 displayed
and 366 inline mathematical expressions parsed without syntax errors.
This validates rendering syntax, not the scientific assumptions.

README.md contains the equations and all nine diagrams directly in Markdown.
There are no separate image files, image directory, or diagram-generation
program. GitHub renders its LaTeX mathematics and Mermaid diagrams; a local
preview needs support for those two formats. A raw text editor shows their
source. The diagrams state the series/parallel topology, strain compatibility,
recruitment condition, integrated rupture-rate comparison, and loss of path stress.

Diagram rendering and mathematical syntax are checked separately from
application behavior. Such checks are not experimental validation,
parameter-identifiability evidence, or a production refit. Application
source, requirements, and original experimental data were unchanged by that
earlier documentation-only correction. Subsequent debugging changes are
listed explicitly in README.md under Debugging Changes.

## Documentation and Software References

- [Mechanical derivations and implementation assumptions](README.md)
- [Python virtual environments](https://docs.python.org/3/library/venv.html)
- [Python Tkinter file dialogs](https://docs.python.org/3/library/dialog.html#native-load-save-dialogs)
- [Python ttk widgets and disabled/selected states](https://docs.python.org/3.14/library/tkinter.ttk.html)
- [openpyxl read-only workbooks](https://openpyxl.readthedocs.io/en/stable/optimized.html)
- [Windows read-only shared file access](https://learn.microsoft.com/en-us/windows/win32/api/fileapi/nf-fileapi-createfilew)
- [SciPy least_squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html)
- [VS Code Python launcher quotation issue](https://github.com/microsoft/vscode-python/issues/26274)
