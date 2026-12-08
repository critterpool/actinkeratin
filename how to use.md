# How to Use

The mechanics, derivation, historical branch-allocation rule, numerical
changes and limitations are in [README.md](README.md).

## Files

Keep these four visible files together:

- fitter.py: select experimental data and fit each selected curve.
- simulator.py: calculate a response from explicit saved model parameters.
- README.md: model and fitting specification.
- how to use.md: operating instructions.

The hidden .gitignore excludes everything except these files and itself.
Raw data, results, environments and other folders can be kept locally but
are not included in Git. No input or output folder is required inside the
repository. fitter.py imports simulator.py; neither needs study.py.

## Python Environment

Use Python 3.11 or newer with NumPy, SciPy, Matplotlib and openpyxl.
The tested versions are Python 3.14, NumPy 2.4.6, SciPy 1.17.1,
Matplotlib 3.10.9 and openpyxl 3.1.5. Tkinter, normally included with the
Windows Python installation, supplies the dialogs.

Select that environment as the Python interpreter in the editor.
Packages must be installed into that same environment. A package missing
from another interpreter does not become available by selecting its files.

One-time installation, if needed, is:

~~~text
python -m pip install numpy==2.4.6 scipy==1.17.1 matplotlib==3.10.9 openpyxl==3.1.5
~~~

There is intentionally no separate requirements file. openpyxl is needed
only when workbook filtering is enabled; ordinary CSV fitting does not
import it.

## Fit Experimental Curves

1. Open fitter.py and use the editor's Run Python File command.
2. Select the experimental CSV in the file dialog.
3. Select the output folder in the next dialog.
4. Select the cell lines, treatments, dosages and displacement rates in
   the condition-selection window. More experimental files can be added
   using that window's existing file-selection control.
5. Leave video filtering off to fit all selected traces, or enable it
   and select the classification workbook as described below.
6. Confirm the selection. Detection runs before fitting, separately for
   each trace and L value. Progress and the current starting guess are
   reported while fitting.

Cancelling a picker does not start fitting. No command-line input path,
output path or manual branch-count setting is required for this workflow.
Do not add literal quote characters inside the filename passed to Python.

The default L is four measured points on each side. Default simulation
strain step is 0.002, gauge length is 20 um, and the initial per-start
evaluation budget is 300. These defaults do not need to be supplied.

## Optional Video Filtering

Filtering is off by default. When enabled:

- Choose the workbook containing the experiment-specific sheet titles,
  video numbers, classifications and rupture annotations.
- Classification 1 is initially selected; classes 2-5 and N/A are off.
- The ruptured selection is on by default. With it enabled, videos marked
  not ruptured are excluded completely, not fitted as partial failures.
- The workbook video number equals the date-specific sample number minus
  one. It is not derived from the overall sample number.
- Sheet metadata and CSV metadata are matched using their normalized
  date, treatment, duration, dosage, displacement and displacement rate.
  Ambiguous duplicate or unmatched records are reported rather than
  silently guessed.

Only structured condition-column CSVs carry the complete metadata needed
for this workbook matching. Without a workbook, filtering remains off
and the selected experimental traces remain usable.

## Supported Experimental CSVs

### Condition-Column Format

Required column names are exactly:

~~~text
CellLine,Treatment,Dosage,Duration,Displacement,Displacement Rate,Date,Overall SampleNumber,Date SampleNumber,Time,Strain,Stress
~~~

Additional columns are allowed. Dosage and Duration may be blank for
conditions without those values; the other condition fields must be
populated. Sample identifiers must be positive integers. Dates support
MM-DD-YY, MM-DD-YYYY and YYYY-MM-DD.

- Time is in seconds.
- Strain is a percentage: 5 means engineering strain 0.05.
- Stress is already corrected and expressed in kPa. No legacy stress
  divisor is applied to this format.
- Displacement Rate must contain its speed and units, for example 10um_s.
  Strain rate is displacement rate divided by the 20 um default gauge
  length. Displacement is separate protocol metadata.
- Overall SampleNumber identifies the trace in outputs.
  Date SampleNumber identifies its video within a dated experiment.

The supplied HaCaT PVIgG combined CSV uses this format.

### Legacy Experiment-Name Format

Required columns are:

~~~text
Exp,SampleNumber,TimeAdjusted,Strain,Stress
~~~

Strain is again a percentage. Exp supplies the protocol identity and
displacement rate. Supported explicit speed labels include 10um_s,
10um/s and their supported micrometre-symbol variants.

Recognized older experiment-name mappings are retained from the existing
analysis code. A speed-less, unrecognized protocol is rejected rather
than assigned an invented rate.

The original in-memory stress corrections are applied once:

| Experiment marker | Divide input stress by |
| --- | ---: |
| Str0 | 5.774328 |
| Str1 | 18.73362 |
| Neither marker | 1 |

Do not feed already corrected legacy stress through these divisors again.
Use the condition-column schema for the supplied already corrected data.

### Cleaning Applied in Memory

Rows with missing, nonnumeric or nonfinite time/strain/stress are skipped
and counted. Traces are sorted by time; duplicate-time rows are handled
by the existing reader. Stress is zeroed at the first retained point.
Measurements after the first stress maximum are excluded by default.
Original CSVs and workbooks are never edited.

## Outputs

The chosen folder receives run.json, selection_audit.csv and per-trace
folders. Each trace contains the detected-event CSVs, raw-data plot and
one result set per L value when several L values are requested.

For an accepted model, the principal files are:

- fit.json: model parameters, acceptance, branch counts, processing,
  optimizer information and error measures in one record.
- fit_plot.png: experimental points and the fitted model in the existing
  single-axis layout, with path counts and event markers.
- fit_predictions.csv: measured and predicted stresses.
- fit_summary.csv: fitted parameter values.
- events.csv: model recruitment and rupture events.

Dataset-level error summaries and plots use accepted results.
failed_fits.csv records rejections, numerical failures and export errors.
A rejected candidate is never labelled accepted merely because its
loading-curve error is small. A solver reaching its evaluation budget
can still pass the historical quality gates; see the limitations in the
README rather than interpreting the word accepted as proof of accuracy.

Accepted model parameters are written before CSV/plot export. An export
failure does not reclassify the mechanical result as a model rejection.
The saved record distinguishes accepted parameters from failed export.

## Simulate Saved Parameters

Open simulator.py and run it. Choose an accepted fit.json or an explicit
parameter JSON, then choose a simulation output folder. The simulator
requires a nonempty explicit branches list; it does not silently create
1,000 branches.

Without overrides, strain rate comes from the saved fit metadata; a bare
parameter JSON without fit metadata defaults to 0.5/s. Maximum strain and
strain step come from the saved parameter record. Its saved seed controls
the seeded rupture thresholds. The legacy mean-field and discrete mode
names select the same seeded binary-path algorithm in this implementation;
neither is a separate bond-thinning model.

The output folder receives parameters.json, trace.csv, summary.json and
trace_plot.png.

## Explicit Paths Without Dialogs

For an existing Python environment, explicit paths remain supported:

~~~text
python fitter.py "C:/Data/experiment.csv" --output-dir "C:/Results/curve-driven"
python simulator.py --config "C:/Results/accepted/fit.json" --output-dir "C:/Results/simulation"
~~~

Both paths must be given to suppress the corresponding default pickers.
Use fitter.py --help or simulator.py --help for the existing optional
arguments. These arguments are not prerequisites for the GUI workflow.
