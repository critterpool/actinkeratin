# Actin-Keratin Model

A strain-controlled, parallel spring-Maxwell model with delayed recruitment,
irreversible path rupture, and independent parameter fitting for each
experimental stress-strain curve.

**Installation, GUI operation, supported input formats, outputs, and HPCC
instructions: [HowToRun.md](HowToRun.md).**

This repository contains one analysis program, [fitter.py](fitter.py), and its
mechanical calculation module, [simulator.py](simulator.py). Event detection,
branch construction, optimization, acceptance checks, and output writing are
integrated into fitter.py. There is no separate study.py and no circular
import between analysis programs.

## Contents

- [Scope and Assumptions](#scope-and-assumptions)
- [Mechanical Models](#mechanical-models)
- [Constitutive Derivations](#constitutive-derivations)
- [Recruitment and Time Integration](#recruitment-and-time-integration)
- [Rupture and Load Sharing](#rupture-and-load-sharing)
- [Experimental Processing](#experimental-processing)
- [Detection and Branch Construction](#detection-and-branch-construction)
- [Parameters and Bounds](#parameters-and-bounds)
- [Code Execution](#code-execution)
- [Detailed Fitting Derivations](#detailed-fitting-derivations)
- [Interpretation and Limitations](#interpretation-and-limitations)
- [Consolidation Changes](#consolidation-changes)
- [References](#references)

## Scope and Assumptions

1. Loading is represented by a **positive constant engineering strain rate**.
   The imposed strain is prescribed; the applied force is not held constant.
   The model does not implement general unloading cycles, bending, or spatial
   stress redistribution.
2. Every parallel path experiences the same imposed total strain. Stresses
   add. Each Maxwell path has a spring and dashpot in series.
3. Zero-slack Maxwell paths represent an **actin-associated** contribution;
   positive-slack Maxwell paths represent **keratin-associated** delayed
   recruitment. One additional spring is a separate phenomenological elastic
   path, not another counted actin or keratin Maxwell branch.
4. These labels are modeling assignments. Curve features do not identify
   individual filaments or their molecular origin. Experiments on monolayers
   motivate the distinction between low-strain actomyosin response and
   progressive high-strain keratin loading [1]; they do not establish the
   branch-allocation rule used here.
5. Each path is either intact or irreversibly broken. Broken paths contribute
   zero measured stress. There is no healing or gradual surviving-bond
   multiplier within an intact path.
6. The rupture law is a stress-based, Bell-type phenomenological law [3].
   A path's constitutive stress is used directly. No cross-sectional area,
   per-bond force conversion, or division by a surviving population is inferred.
7. Fluorescence intensity is not an input. Branch numbers come from accepted
   mechanical events, with the explicit minimum and allocation rule below.
8. Measurements are not smoothed before fitting. Event detection and some
   derivative residuals perform their own stated calculations. Simulated
   stress is interpolated to the retained measurement strains; missing
   measurements are not imputed.
9. Stress corrections, baseline subtraction, peak clipping, detector cutoffs,
   parameter bounds, objective weights, and acceptance tolerances are
   **implementation assumptions**, not additional constitutive laws.
10. The default fit uses a fixed random seed for rupture thresholds.
    Repeating one parameter vector reproduces its simulated events; it is
    not an average over independent realizations.

Implementation authority: the equations below correspond to the current
functions in fitter.py and simulator.py. References motivate established
rheology and rupture concepts; project-specific heuristics are identified as
such rather than attributed to the papers.

## Mechanical Models

### Components and Units

| Symbol | Meaning | Units |
| --- | --- | --- |
| $\varepsilon$ | Imposed engineering strain | dimensionless |
| $\dot{\varepsilon}$ | Prescribed engineering strain rate | $\mathrm{s}^{-1}$ |
| $K_a$ | Separate spring stiffness, stored as elastic.K0 | kPa |
| $K_j$ | Spring stiffness in Maxwell branch $j$ | kPa |
| $\eta_j$ | Dashpot viscosity in Maxwell branch $j$ | kPa s |
| $c_j$ | Slack/recruitment strain, stored as slack_strain | dimensionless |
| $\varepsilon_{d,j}$ | Dashpot strain in branch $j$ | dimensionless |
| $\sigma_{M,j}$ | Constitutive Maxwell stress before rupture masking | kPa |
| $b_a,b_j$ | Spring/Maxwell intact states | 0 or 1 |
| $k_{0,a},k_{0,j}$ | Zero-stress rupture rates | $\mathrm{s}^{-1}$ |
| $\sigma_{c,a},\sigma_{c,j}$ | Rupture stress scales | kPa |
| $\tau_j=\eta_j/K_j$ | Maxwell relaxation time | s |
| $H_j$ | Accumulated rupture exposure | dimensionless |

The term "stiffness" here denotes a stress-strain modulus, not a force per
displacement. A 30 kPa bound on $K_j$ is not a 30 kPa cap on branch stress.

### Maxwell Element

A spring and a dashpot in series carry the same stress. Their strains add.

~~~mermaid
flowchart LR
    A["Left terminal"] --- K["Spring: K_j"]
    K --- V["Dashpot: eta_j"]
    V --- B["Right terminal"]
~~~

### Standard Linear Solid and Generalized Maxwell Model

A spring in parallel with one zero-slack Maxwell branch is a standard linear
solid when rupture is disabled. Additional zero-slack Maxwell branches form a
generalized Maxwell response. These are limiting cases of the full model [7].

~~~mermaid
flowchart LR
    L["Common left terminal"] --- S["Separate spring: K_a"]
    S --- R["Common right terminal"]
    L --- K["Maxwell spring: K_1"]
    K --- V["Dashpot: eta_1"]
    V --- R
~~~

A Kelvin-Voigt element would place a spring and dashpot directly in parallel.
That is **not** the topology of an individual Maxwell branch in this code.

### Full Recruited, Breakable Model

~~~mermaid
flowchart LR
    L["Common imposed strain"] --- A["Separate spring: K_a"]
    A --- BA["Intact state: b_a"]
    BA --- R["Sum surviving path stresses"]
    L --- AK["Actin-associated spring: K_j"]
    AK --- AV["Dashpot: eta_j"]
    AV --- AB["Intact state: b_j"]
    AB --- R
    L --- C["Slack threshold: c_j"]
    C --- KK["Keratin-associated spring: K_j"]
    KK --- KV["Dashpot: eta_j"]
    KV --- KB["Intact state: b_j"]
    KB --- R
~~~

The actin and keratin rows represent sets of independently parameterized
Maxwell paths, not a single shared path. The slack node denotes the
tension-activation condition; it is not an additional fitted spring.

## Constitutive Derivations

### Hookean Spring

For the separate spring,

$$
\sigma_a=K_a\varepsilon.
$$

For the spring inside Maxwell branch $j$,

$$
\sigma_{M,j}=K_j\varepsilon_{e,j}.
$$

Both relations assume a linear branch response. Nonlinear total curves can
still arise from recruitment, time dependence, and path loss.

### Newtonian Dashpot and Maxwell Equation

The series dashpot satisfies

$$
\sigma_{M,j}=\eta_j\dot{\varepsilon}_{d,j}.
$$

Once the slack is taken up,

$$
\varepsilon-c_j=\varepsilon_{e,j}+\varepsilon_{d,j}
=\frac{\sigma_{M,j}}{K_j}+\varepsilon_{d,j}.
$$

Differentiating with fixed $K_j$ and $c_j$ gives

$$
\dot{\varepsilon}
=\frac{\dot{\sigma}_{M,j}}{K_j}
+\frac{\sigma_{M,j}}{\eta_j},
\qquad
\boxed{\dot{\sigma}_{M,j}+\frac{1}{\tau_j}\sigma_{M,j}
=K_j\dot{\varepsilon}}.
$$

Multiplication by the integrating factor $\exp(t/\tau_j)$ and integration
over an active interval $\Delta t_a$ gives

$$
\boxed{
\sigma_{M,j}^{n+1}
=\eta_j\dot{\varepsilon}
+\left(\sigma_{M,j}^{n}-\eta_j\dot{\varepsilon}\right)
e^{-\Delta t_a/\tau_j}
}.
$$

Thus, after recruitment at zero initial stress during constant-rate loading,

$$
\sigma_{M,j}(\varepsilon)=
\begin{cases}
0,&\varepsilon\le c_j,\\
\eta_j\dot{\varepsilon}
\left[1-\exp\left(-\dfrac{\varepsilon-c_j}
{\dot{\varepsilon}\tau_j}\right)\right],&\varepsilon>c_j.
\end{cases}
$$

Immediately after recruitment the response is approximately
$K_j(\varepsilon-c_j)$. At long active times it approaches
$\eta_j\dot{\varepsilon}$. These limits follow from the equation, not from
additional fit constraints.

For a held strain after loading, the active Maxwell stress decays as
$\sigma_{M,j}(t)=\sigma_{M,j}(t_0)e^{-(t-t_0)/\tau_j}$. This is the Maxwell
limiting response; the current simulator's public run assumes positive
constant-rate loading rather than an arbitrary hold protocol.

### Standard Linear Solid Response

With one intact zero-slack Maxwell branch and rupture disabled,

$$
\sigma(\varepsilon)
=K_a\varepsilon+
\eta_1\dot{\varepsilon}
\left(1-e^{-\varepsilon/(\dot{\varepsilon}\tau_1)}\right).
$$

For a small instantaneous strain step, the corresponding relaxation modulus
is $K_a+K_1e^{-t/\tau_1}$. The long-time equilibrium modulus is $K_a$;
the instantaneous modulus is $K_a+K_1$.

### Total Stress and the Counterfactual Response

The fitted, surviving-path stress is

$$
\boxed{
\sigma(\varepsilon)=b_aK_a\varepsilon+
\sum_{j=1}^{M}b_j\sigma_{M,j}
}.
$$

Here $M$ counts all Maxwell branches, both initially active and slack.

The code also records

$$
\Gamma(\varepsilon)=K_a\varepsilon+\sum_{j=1}^{M}\sigma_{M,j}.
$$

$\Gamma$ is the response before rupture states are applied. Constitutive
states continue to be calculated after a path is removed, so this is an
intact-path **counterfactual**, not additional measured stress and not the
post-rupture surviving load. The default target is $\sigma$, not $\Gamma$.

## Recruitment and Time Integration

### Activation Condition

The strain available to the branch spring is
$\varepsilon-\varepsilon_{d,j}$. A slack branch is active when

$$
\varepsilon-\varepsilon_{d,j}>c_j.
$$

Zero-slack branches are treated as active from the start. At zero imposed
strain, their initial stress remains zero: activity does not imply prestress.

The default strain grid has step $\Delta\varepsilon=0.002$, with a possible
shorter final step. Under constant rate,

$$
t_n=\frac{\varepsilon_n}{\dot{\varepsilon}},
\qquad
\Delta t_n=\frac{\varepsilon_{n+1}-\varepsilon_n}{\dot{\varepsilon}}.
$$

### Recruitment Inside a Step

For a branch that becomes active during a step, the implementation computes

$$
\Delta t_a=
\operatorname{clip}\left(
\frac{\varepsilon_{n+1}-\varepsilon_{d,j}^{n}-c_j}
{\dot{\varepsilon}},0,\Delta t_n\right),
\qquad
\Delta t_i=\Delta t_n-\Delta t_a.
$$

The Maxwell update uses $\Delta t_a$, not the entire step. The first recorded
recruitment strain is
$\varepsilon_{n+1}-\dot{\varepsilon}\Delta t_a$.
This avoids applying a full step of loading or rupture exposure before a
branch has recruited.

The dashpot update follows by integrating $\dot{\varepsilon}_{d,j}
=\sigma_{M,j}/\eta_j$:

$$
\varepsilon_{d,j}^{n+1}
=\varepsilon_{d,j}^{n}
+\frac{\sigma_{M,j}^{n}}{\eta_j}\Delta t_i
+\dot{\varepsilon}\Delta t_a
+\frac{\sigma_{M,j}^{n}-\eta_j\dot{\varepsilon}}{K_j}
\left(1-e^{-\Delta t_a/\tau_j}\right).
$$

The inactive-interval term is retained by the implementation. Under the
normal monotonic loading history, initially slack branches start at zero
stress and dashpot strain.

## Rupture and Load Sharing

### Stress-Dependent Rupture Rate

For each Maxwell path,

$$
k_{\mathrm{off},j}
=k_{0,j}\exp\left(\frac{|\sigma_{M,j}|}{\sigma_{c,j}}\right).
$$

The separate spring uses its own parameters and $|K_a\varepsilon|$.
An increase in stress magnitude by $\sigma_{c,j}$ multiplies the off-rate by
$e$. This adopts the exponential stress sensitivity of a Bell-type law [3];
the fitted stress scale is not claimed to be a directly identified molecular
activation length.

For floating-point protection the exponential argument is clipped to
$[-700,700]$. This numerical safeguard does not establish physical validity
at arbitrarily large stress.

### Exposure, Survival, and Binary Rupture

For an intact, recruited path, define cumulative exposure

$$
H_j(t)=\int_{t_{\mathrm{rec},j}}^t k_{\mathrm{off},j}(s)\,ds.
$$

The usual survival equation $\dot{S}_j=-k_{\mathrm{off},j}S_j$, $S_j(0)=1$,
has solution $S_j=e^{-H_j}$. Inverse-transform sampling gives a unit-exponential
threshold

$$
U_j\sim\operatorname{Uniform}(0,1),\qquad
h_j=-\ln U_j,\qquad
b_j=\mathbf{1}_{H_j<h_j}.
$$

The default simulation draws these thresholds once with seed 1. Each step
uses the end-of-step rate:

$$
H_j^{n+1}=H_j^n+
k_{\mathrm{off},j}(\sigma_{M,j}^{n+1})\,\Delta t_a.
$$

The spring uses the full $\Delta t_n$. Rupture is recorded at the step-end
strain when exposure first crosses the threshold. Subsequent contribution
is zero and its exposure is no longer accumulated.

**The function name simulate_mean_field is inherited. Its current path
states are sampled binary threshold realizations, not continuously decaying
mean surviving fractions.** Fixed-seed evaluations are repeatable, but this
does not remove seed dependence or make the fit an ensemble average.

The optional discrete simulator instead draws per-step Bernoulli events with
$p=\operatorname{clip}(k_{\mathrm{off}}\Delta t,0,1)$. This is a time-step
approximation; it is not exact Gillespie simulation. The main fitter does
not use that mode. The exact constant-rate interval probability
$1-e^{-k_{\mathrm{off}}\Delta t}$ appears as a diagnostic in the threshold
simulation; it is not the discrete-mode Bernoulli update.

~~~mermaid
stateDiagram-v2
    [*] --> Slack
    Slack --> IntactLoaded: Recruitment condition reached
    IntactLoaded --> IntactLoaded: Update stress and exposure
    IntactLoaded --> Broken: Exposure crosses fixed threshold
    Broken --> Broken: Contribution stays zero
~~~

Initially active paths enter the loaded state at zero strain. The spring has
no slack stage.

### What Is Shared After a Break

Parallel paths share **strain**, not equal force. Immediately removing one
path reduces the total required stress under the prescribed displacement.
There is no operation that divides its released load among the surviving
paths. Their constitutive stresses continue to follow their own strain
history and relaxation equations. Force-controlled redistribution would
require a different boundary-condition calculation.

Complete failure requires the spring and every Maxwell path to have broken.
The fitting acceptance rule can also allow the spring to be broken with at
most one Maxwell path remaining; that is not literal complete failure.

### Model-State Outputs

- spring and branch "bond fraction" fields are binary path-state quantities
  in the default implementation.
- n_surviving includes intact paths that have not recruited.
- active_branches is the simulator's recruitment/activation counter; it is
  not filtered by rupture and must not be interpreted as the number of
  surviving load-bearing paths.
- Actin/keratin legend totals describe the constructed model, including
  later-broken and not-yet-recruited branches.

## Experimental Processing

The required CSV schema, accepted names, units, and all user-facing options
are specified in [HowToRun.md](HowToRun.md#input-csv-format). The following
equations document the actual transformations.

For a configured gauge length $\ell_0=20~\mu\mathrm m$ by default and prescribed
speed $v$ read from Displacement Rate in condition-column CSVs, or extracted
from the experiment name in legacy CSVs,

$$
\dot{\varepsilon}=\frac{v}{\ell_0}.
$$

The legacy speed-less protocol families use $v=10~\mu\mathrm m\,\mathrm s^{-1}$
as recorded in the supplied experimental analysis. An explicit speed takes
precedence. A 50 or 60 micrometre stretch-distance label is not substituted
for the gauge length.

CSV strain is assumed to be a percentage:

$$
\varepsilon_i=0.01\,\mathrm{Strain}_{\mathrm{CSV},i}.
$$

For legacy experiment-name CSVs, the inherited stress normalization is

$$
\sigma_i^{c}=\frac{\mathrm{Stress}_{\mathrm{CSV},i}}{d},
\qquad
d=
\begin{cases}
5.774328,&\text{Str0 label},\\
18.73362,&\text{Str1 label},\\
1,&\text{otherwise}.
\end{cases}
$$

Its provenance is the supplied OlderCurveDataAnalysis.py,
parse_experiment_metadata and normalize_stress. These constants are
experimental processing choices, not optimization variables. The reference
file is not a runtime dependency and is not redistributed here. Its physical
calibration and uncertainty are not established by the fitting code.

Condition-column CSVs instead contain already processed stress. They use
$d=1$ regardless of date or treatment; neither the classification workbook
nor a constructed experiment label supplies a calibration factor. Stress in
kPa and strain in percent are explicit schema assumptions. Values are not
rescaled to improve a fit or inferred from their magnitude.

Legacy rows are grouped by the original Exp and SampleNumber; condition-column
rows use the full condition/date metadata and their sample identities. The
two identifiers Overall SampleNumber and Date SampleNumber remain separate.
The former identifies output samples; the latter provides the date-local
video join described below. Invalid measurements
are discarded and reported, times are sorted, and duplicate timestamps retain
the first valid row. By default,

$$
\sigma_i=\sigma_i^c-\sigma_0^c,
$$

then the curve is retained through its first maximum stress. All corrections
are in memory. An already corrected Str0/Str1 CSV would be corrected again;
the input must therefore have the processing state specified in HowToRun.

These steps do not validate a constant-rate model or a 20 micrometre gauge
length for an individual specimen. Default clipping excludes post-peak
measurements, so pre-peak agreement alone does not validate post-peak behavior.

### Condition Selection and Video-Record Matching

The GUI presents the values actually loaded for cell line, treatment, dose,
exposure duration, stretch distance, displacement rate, and date. All initial
condition values are selected. Additional CSVs can be loaded without copying
them into this repository. A curve remains a separate fitting problem even
when several dates contribute to the same comparison group. Comparison
groups retain all six non-date condition fields, including the rate; the
program does not pool stress measurements across specimens.

Workbook filtering is an optional **selection operation**, not a mechanical
law, data correction, weight, or fitted parameter. Its master checkbox starts
off. When enabled, the selected classes initially form $\mathcal C=\{1\}$,
and the ruptured-video checkbox starts on. Classes 2-5 and literal N/A can be
selected explicitly. Nonruptured records and unknown rupture statuses are
excluded entirely whenever workbook filtering is enabled.

For curve $i$, let $s_i$ denote its positive, date-specific sample number,
and let $v_j$ denote the nonnegative workbook video number on row $j$.
An eligible row must satisfy

$$
v_j=s_i-1,
\qquad
\operatorname{date}_j=\operatorname{date}_i,
\qquad
m_{j,f}=m_{i,f}\quad\text{for every condition field }f
\text{ stated in the tab title}.
$$

Overall SampleNumber is not substituted for $s_i$. Date strings use
month-day-year in the supplied files: 03-06-24 means March 6, 2024. ISO dates
are also accepted. Matching normalizes case, whitespace, micro-symbols, and
slash/underscore separators; it does not equate different concentration or
time units. Metadata omitted from a title is not guessed. If one workbook
row could apply to multiple selected curves, or multiple rows match one
curve, fitting is blocked rather than arbitrarily assigning the record.

Let $A_i$ indicate that the selected condition checkboxes admit curve $i$,
$U_i$ indicate a unique matching workbook record, $c_i$ denote that record's
classification, and $R_i$ indicate that Rupture? is explicitly true. With
the ruptured-video checkbox selected, the inclusion indicator is

$$
I_i=
\begin{cases}
A_i,&\text{workbook filtering off},\\
A_i U_i\,\mathbf 1[c_i\in\mathcal C]R_i,
&\text{workbook filtering on}.
\end{cases}
$$

Clearing the ruptured-video checkbox selects no curves; it never activates
nonruptured fitting. A missing workbook row, missing class, or unknown
rupture status does not count as an affirmative observation. In particular,
an empty classification is distinct from the literal N/A class. The workbook
records selection evidence only: it does not set simulated rupture strains
or replace the mechanical break targets detected from a selected curve.

The supplied 13-curve PVIgG CSV and saved filtering workbook retain
date-specific samples **3, 4, 6, 8, 10, and 13** under the initial class-1,
ruptured selection. This is an indexing/selection check, not a validation of
the classification scheme or a successful optimization. A default-filtered
comparison describes this selected population, not all recorded videos.

The following assumptions and changes are explicit:

- The new CSV schema supplies already processed stress, prescribed speed,
  and separate overall/date-specific identifiers. The legacy reader remains
  available with its original stress corrections.
- The workbook is read-only, with cached saved values and no formula
  evaluation. Sheet titles provide only their stated metadata. The reader
  closes the workbook after reading, following the
  [openpyxl read-only API](https://openpyxl.readthedocs.io/en/stable/optimized.html).
- Classifications are supplied annotations. No meaning or numerical ordering
  of classes beyond exact membership is inferred by the fitter.
- Filtering removes entire curves before event detection and optimization;
  it does not smooth, interpolate, duplicate, or alter retained measurements.
  Existing baseline subtraction and peak clipping still apply in memory.
- All detector thresholds, branch-allocation rules, constitutive updates,
  rupture parameters, residuals, optimizer bounds, and acceptance tests are
  unchanged. In particular, filtering off does not implement censoring:
  the inherited near-peak failure requirement still applies, even to a
  video whose nonrupture annotation is being ignored.
- selection.json and selection_audit.csv record settings, exclusions, source
  paths, workbook SHA-256, and matching sheet/row/video. Each fitted curve's
  optimizer-result provenance also includes its metadata and selection.

The original CSV and workbook are never rewritten. The workbook is not a
runtime requirement when filtering is off. Detailed headers, supported tab
titles, date conventions, and GUI steps are specified in
[HowToRun.md](HowToRun.md#optional-video-filtering).

## Detection and Branch Construction

### Slopes on the Measured Strain Grid

For event detection, finite measurements are ordered by strain and duplicate
strain coordinates are removed without averaging. Let $(\varepsilon_i,\sigma_i)$
be these ordered unique points. The default integer offset is $L=4$:

$$
S_i^-=\frac{\sigma_i-\sigma_{i-L}}{\varepsilon_i-\varepsilon_{i-L}},
\qquad
S_i^+=\frac{\sigma_{i+L}-\sigma_i}{\varepsilon_{i+L}-\varepsilon_i},
\qquad
\Delta S_i=S_i^+-S_i^-.
$$

$L$ is an index distance in measured points, not a strain interval, a branch
count, or a parameter fitted continuously by least squares. Changing sampling
density changes the physical span of the comparison. Finite differences on
irregular grids and noise-sensitive differentiation are discussed in [5,6];
the particular detector thresholds below are project choices.

At least $2L+1$ unique points are needed for a slope center. The event routines
also require three candidate centers to identify an interior extremum, so
the event list can be empty even when the initial slope calculation exists.

### Recruitment Events

A positive local maximum satisfies

$$
\Delta S_i>0,\qquad
\Delta S_i\ge\Delta S_{i-1},\qquad
\Delta S_i>\Delta S_{i+1}.
$$

Candidates before strain 0.05 are excluded. Remaining candidates are checked
from largest slope increase to smallest. An event is accepted only if it is
at least three median positive measured-strain spacings from every already
accepted event. Accepted events are finally ordered by strain.

There is one slack Maxwell branch for each accepted event, at that event's
measured strain. No midpoint branches or 1.5-times expansion is introduced.

### Break Targets

Two evidence lists are constructed:

1. Negative local minima in $\Delta S$, retained only when at least two of
   the values at offsets 0, 1, and 2 are negative.
2. Local maxima of the raw adjacent-point drop
   $D_m=\sigma_m-\sigma_{m+1}$, with
   $D_m\ge0.10\,\operatorname{mean}(|\sigma|)$ in the local $L$ window.
   Their target strain is the midpoint of the two measurements.

Break candidates before strain 0.05 are excluded. Each list is ranked by its
own strength; the merge interleaves the ranks, giving raw-drop evidence
priority at an equal rank. Nearby duplicates within three median measured
strain spacings are merged, preferring a raw-drop record over a slope-drop
record. The full accepted target list is retained, without a branch-budget cap.

These events are **targets inferred from the measured curve**, not events
read from a simulated rupture history. A slope drop can reflect relaxation,
noise, or overlapping events; assigning one accepted target to one model
path is a phenomenological construction, not molecular identification.

### Counting Actin and Keratin Paths

Let $N_{\mathrm{up}}$ be the accepted recruitment count and
$N_{\mathrm{down}}$ the accepted break-target count. Then

$$
N_{\mathrm{keratin}}=N_{\mathrm{up}},
\qquad
N_{\mathrm{actin}}=
\max(1,N_{\mathrm{down}}-N_{\mathrm{up}}-1),
$$

$$
\boxed{
B=1+N_{\mathrm{actin}}+N_{\mathrm{keratin}}
=\max(2+N_{\mathrm{up}},N_{\mathrm{down}})
}.
$$

$B$ includes the separate spring exactly once. At least one initially active
Maxwell branch is mandatory; zero detected recruitments can yield zero slack
branches. Four recruitments and eight break targets give four keratin
Maxwells, three actin Maxwells, and one spring.

Counts and thresholds remain fixed for that optimization. A different $L$
can produce a different branch arrangement and hence a different fit.

### Initial Values Without Placeholder Branches

The combined fitter begins with ModelParameters(branches=[]). With a JSON
seed, the loader is explicitly told not to build default branches. Only
accepted events determine the branch list constructed for optimization.

Without supplied Maxwell seeds, aggregate initial actin values are
$K=6~\mathrm{kPa}$ and $\eta=20~\mathrm{kPa\,s}$, divided equally among the
initially active branches. Initial slack-branch values are
$K=30~\mathrm{kPa}$ and $\eta=30~\mathrm{kPa\,s}$.
Rupture guesses fall back to the seed's fracture parameters.
Supplied Maxwell seeds contribute group totals/medians as implemented in
params_with_recruitment_strains. Bounds and data-driven alternative starts
are then applied.

Equal initial values or division of an aggregate response are starting
assumptions only. All branches are fitted independently; none is constrained
to remain identical to another.

## Parameters and Bounds

For $M=N_{\mathrm{actin}}+N_{\mathrm{keratin}}$ Maxwell branches, default stress
fitting varies

$$
K_a,\quad
\{K_j,\eta_j,k_{0,j},\sigma_{c,j}\}_{j=1}^{M},
\quad k_{0,a},\sigma_{c,a}.
$$

There are $4M+3$ fitted variables. With rupture parameters fixed, or for the
counterfactual gamma target, only $2M+1$ mechanical variables are varied.
Detected $c_j$ values are not optimized. Positive stiffness, viscosity, rate,
and stress-scale parameters are represented logarithmically internally.

The positive adjacent-slope scale is

$$
K_{\mathrm{slope}}=1.5\,\operatorname{percentile}_{95}
\left(
\frac{\sigma_{i+1}-\sigma_i}{\varepsilon_{i+1}-\varepsilon_i}
\;\middle|\; \varepsilon_{i+1}>\varepsilon_i,\ S_i>0
\right).
$$

When available, it bounds stiffnesses in addition to global bounds.
Each Maxwell modulus has a global upper bound of 30 kPa; the separate spring
has a global upper bound of $10^4$ kPa. These are per-parameter bounds, not
a physical identification of a filament modulus or total tangent stiffness.

| Fitted parameter | Global interval before trace-specific restrictions |
| --- | --- |
| $K_a$ | $10^{-8}$ to $10^4$ kPa |
| $K_j$ | $10^{-8}$ to 30 kPa |
| $\eta_j$ | $10^{-3}$ to $10^8$ kPa s |
| $k_0$ for each fitted path | $10^{-15}$ to $10^2$ $\mathrm{s}^{-1}$ |
| $\sigma_c$ for spring/initially active paths | $10^{-4}$ to $10^2$ kPa |
| $\sigma_c$ for slack paths | Lower bound raised to $10^{-3}$ kPa |

Rupture stress scales also receive the implemented experimental-peak upper
bound, with lower-bound protection. These bounds are hypotheses about the
fitting search space, not universal physical constants.

Define the branch-active time scale

$$
T_j=\max\left(
\frac{\varepsilon_{\mathrm{peak}}-c_j}{|\dot{\varepsilon}|},
\Delta t_{\mathrm{exp}}
\right).
$$

$\Delta t_{\mathrm{exp}}$ is the finite sorted time span divided by one fewer
than the number of time measurements; it is not a median adjacent interval.
When unavailable, the fallback is $\Delta\varepsilon/|\dot{\varepsilon}|$.

The implemented viscosity upper limit is

$$
\eta_{j,\max}
=\min\left(
10^8\,\mathrm{kPa\,s},
\max(10^{-3}\,\mathrm{kPa\,s},5K_{j,\max}T_j)
\right),
$$

with quantities evaluated in the consistent units above. This implies
$\tau_j\le\eta_{j,\max}/K_j$, not a hard guarantee that $\tau_j\le5T_j$.
A separate soft residual discourages $\tau_j>5T_j$. The model also
discourages relaxation times below the experimental time scale.

## Code Execution

### Complete Analysis

~~~mermaid
flowchart TD
    G["CSV picker and output-folder picker"] --> R["Read and validate measurements"]
    R --> C["Correct stress; baseline; optional peak clipping"]
    C --> V["GUI condition selection; optional class and rupture filtering"]
    V --> A["Record inclusion and exclusion audit"]
    A --> D["Detect recruitments and break targets for selected L"]
    D --> B["Construct exact actin, keratin, and spring list"]
    B --> N["Generate independent parameter names and bounds"]
    N --> I["Construct data-driven and alternative starting guesses"]
    I --> O["Bounded least-squares search"]
    O --> S["Simulate stress and path rupture"]
    S --> E["Interpolate to measurements and assemble residual vector"]
    E --> O
    O --> Q{"Acceptance checks"}
    Q -->|"Rejected; permitted retries remain"| I
    Q -->|"Accepted"| W["Save parameters, predictions, events, plots, diagnostics"]
    Q -->|"No acceptable candidate"| F["Save failure diagnostics; continue to next fit"]
    W --> NEXT["Next L or experimental curve"]
    F --> NEXT
~~~

The files selected through the GUI need not be inside this repository.
Outputs are written beneath the selected output directory, organized by
experiment, sample, and tested $L$. There is no Git-branch output prefix.
Detailed paths and failure files are specified in HowToRun.md.

### One Objective Evaluation

~~~mermaid
flowchart LR
    X["Encoded positive parameters"] --> P["Decode and rebuild supplied branch list"]
    P --> M["simulate_mean_field"]
    M --> Y["Surviving stress on measured strains"]
    Y --> RS["Stress, shape, event, time-scale, and failure residuals"]
    RS --> J["One fixed-length residual vector"]
~~~

The optimizer minimizes

$$
\Phi(\mathbf{x})=\frac12\|\mathbf{r}(\mathbf{x})\|_2^2.
$$

Residual multipliers are applied before squaring. They are heuristic
priorities, not measurement standard deviations or a calibrated likelihood.
All retained measurement points contribute; the fitter does not downsample
the fitting target.

The solver is SciPy least_squares with bounded trust-region behavior [4,8].
The existing objective, weights, retry rules, and acceptance thresholds are
preserved in this consolidation. The binary event times make the objective
piecewise nonsmooth, so local optimization and finite differences cannot
guarantee a global optimum or unique material parameters.

### Source Map

| Calculation | Functions in the repository |
| --- | --- |
| Input names, corrections, cleaning | fitter.read_experiment_csv, parse_prescribed_strain_rate, experiment_stress_divisor |
| Condition metadata and GUI selection | fitter.prepare_structured_rows, condition_options, choose_experiment_traces |
| Saved workbook annotations and unique video join | fitter.read_video_filter, parse_filter_sheet_title, select_experiment_traces |
| Inclusion/exclusion provenance | fitter.write_selection_audit |
| Slopes and event acceptance | fitter.slope_change_candidates, detected_recruitment_strains, detected_break_strains |
| Branch allocation | fitter.main, params_with_recruitment_strains |
| Independent fit variables and hard bounds | fitter.branch_fit_parameter_names, fit_bounds |
| Parameter initialization and retries | fitter.optimizer_start_vectors, adaptive_start_vectors |
| Mechanical time stepping | simulator.advance_branch_states, simulate_mean_field |
| Rupture rates and thresholds | simulator.koff, koff_array, rupture_thresholds |
| Objective vector | fitter.residuals and its named helper functions |
| Search and stopping | fitter.fit_parameters, FitObjective, StagnationCallback |
| Acceptance | fitter.fit_quality_metrics, fit_quality_problems |
| Exports and plots | fitter.main and write_*/plot_* helpers |

The full residual-by-residual mathematical explanations, initialization
calculations, rejection checks, and stopping rules follow. Their numerical
constants describe this implementation; they are not attributed as physical
laws to the cited literature.

## Detailed Fitting Derivations

The derivations in this section are retained from the branch-specific fitter
documentation and reconciled with the combined program. All references to
fitter.py now refer to the single combined analysis file.

Two distinctions apply throughout:

- A zero-slack index can identify **any** of the initially active Maxwell
  branches, not just the first array entry.
- Detected slack strains are fixed construction inputs. They are not fitted
  distribution endpoints or free recruitment parameters in the normal run.

### Fitting Residuals

The optimizer minimizes:

$$
C
=
\frac{1}{2}
\sum_i r_i^2,
$$

where each $r_i$ is one residual term. The final accepted fit must satisfy
the residual minimization and the after-fit quality checks described below.

#### Stress Residual

At measured point $m$, the weighted stress residual is:

$$
r_{\sigma,m}
=
w_m
\frac{
\sigma_{\mathrm{sim}}(\varepsilon_m)
-
\sigma_{\mathrm{exp}}(\varepsilon_m)
}{
\sigma_{\mathrm{scale}}
}.
$$

The stress scale is:

$$
\sigma_{\mathrm{scale}}
=
\max_m
\left|
\sigma_{\mathrm{exp},m}
\right|.
$$

The weight is larger where the measured stress is larger:

$$
w_m
=
0.25
+
0.75
\frac{
\left|
\sigma_{\mathrm{exp},m}
\right|
}{
\sigma_{\mathrm{scale}}
}.
$$

#### Area Residual

The accumulated stress-error area is:

$$
A_m
=
\int_{\varepsilon_0}^{\varepsilon_m}
\left[
\sigma_{\mathrm{sim}}(\varepsilon)
-
\sigma_{\mathrm{exp}}(\varepsilon)
\right]
d\varepsilon.
$$

The residual is:

$$
r_{\mathrm{area},m}
=
5
\frac{
A_m
}{
\sigma_{\mathrm{scale}}\varepsilon_{\mathrm{scale}}
}.
$$

where:

$$
\varepsilon_{\mathrm{scale}}
=
\max
\left(
\left|
\varepsilon_{\mathrm{peak,exp}}
\right|,
\varepsilon_{\max}-\varepsilon_{\min}
\right).
$$

This term penalizes sustained separation between the simulated and experimental
curves. It does not change the mechanical model.

#### Near-Zero Stress Residual

The fitter penalizes simulated stress that is essentially zero after the curve
has already loaded. For measured point $m$, the checked strain range is:

$$
0.10
<
\varepsilon_m
<
0.90\,\varepsilon_{\mathrm{rupture,exp}}.
$$

The residual is:

$$
r_{\mathrm{near\ zero},m}
=
60
\begin{cases}
1, & \sigma_{\mathrm{sim},m}<10^{-4},\\
0, & \sigma_{\mathrm{sim},m}\ge10^{-4}.
\end{cases}
$$

This is a fitting residual, not only a rejection rule.

#### Low-Stress Residual

The near-zero residual only catches stress below $10^{-4}$. A separate
low-stress residual penalizes simulated stress that is far below the measured
stress before peak. It is evaluated when:

$$
\varepsilon_m
<
0.90\,\varepsilon_{\mathrm{peak,exp}}
$$

and:

$$
\sigma_{\mathrm{exp},m}
\ge
0.10\,\sigma_{\mathrm{scale}}.
$$

The residual is:

$$
r_{\mathrm{low},m}
=
60
\max
\left(
0,
\frac{
0.70\,\sigma_{\mathrm{exp},m}
-
\sigma_{\mathrm{sim},m}
}{
\sigma_{\mathrm{scale}}
}
\right).
$$

This pushes the simulated curve away from long loaded regions with unrealistically
low stress.

#### Local High-Stress Residual

The fitter penalizes local simulated stress spikes that exceed twice the
experimental stress at the same strain. It is evaluated when:

$$
\sigma_{\mathrm{exp},m}
>
0.10\,\sigma_{\mathrm{scale}}
$$

and:

$$
\varepsilon_m
<
0.98\,\varepsilon_{\mathrm{peak,exp}}.
$$

The residual is:

$$
r_{\mathrm{high},m}
=
60
\max
\left(
0,
\frac{
\sigma_{\mathrm{sim},m}
-
2\sigma_{\mathrm{exp},m}
}{
\sigma_{\mathrm{scale}}
}
\right).
$$

Thus:

$$
\sigma_{\mathrm{sim},m}
\le
2\sigma_{\mathrm{exp},m}
\Rightarrow
r_{\mathrm{high},m}=0,
$$

and:

$$
\sigma_{\mathrm{sim},m}
>
2\sigma_{\mathrm{exp},m}
\Rightarrow
r_{\mathrm{high},m}>0.
$$

#### Active Total Stiffness Residual

When `fitter.py` supplies a branch list, the fitter also discourages the sum of
currently load-bearing stiffnesses from becoming much larger than the measured
positive loading slopes. This is a fitting residual only; it does not change
the spring law, Maxwell law, slack rule, or rupture law.

For one experimental strain point $m$, define the active total stiffness:

$$
K_{\mathrm{active},m}
=
I_{a,m}K_a
+
\sum_{j=1}^{n_b}
I_{j,m}K_j.
$$

Here $I_{a,m}=1$ if the spring branch is intact at $\varepsilon_m$, and
$I_{a,m}=0$ after the spring branch has broken. Likewise, $I_{j,m}=1$ if
Maxwell branch $j$ has been recruited and has not broken at $\varepsilon_m$,
and $I_{j,m}=0$ otherwise.

The strain $\varepsilon_m$ is dimensionless, so a stress-strain slope has the
same units as stress:

$$
\left[
\frac{\Delta\sigma}{\Delta\varepsilon}
\right]
=
[\sigma].
$$

Therefore $K_{\mathrm{active},m}$ and $S_{95,L}^{+}$ must be in the same
stress unit as the input `Stress` column.

For branch lists supplied by `fitter.py`, the current effective stiffness cap is:

$$
K_{\mathrm{cap}}
=
1.5S_{95,L}^{+},
$$

where $S_{95,L}^{+}$ is the 95th percentile of positive measured loading
slopes computed with the same offset $L$. No AFM-based numerical cap is
currently applied here.

This active-total cap is separate from the individual Maxwell branch bound
$K_j\le30~\mathrm{kPa}$. Because $K_{\mathrm{active},m}$ is a sum of active
branch stiffnesses, $K_{\mathrm{active},m}$ can be greater than
$30~\mathrm{kPa}$ when several branches are active.

The residual is:

$$
r_{\mathrm{active},m}
=
20
\max
\left(
0,
\frac{
K_{\mathrm{active},m}
-
K_{\mathrm{cap}}
}{
K_{\mathrm{cap}}
}
\right).
$$

Thus:

$$
K_{\mathrm{active},m}
\le
K_{\mathrm{cap}}
\Rightarrow
r_{\mathrm{active},m}=0.
$$

#### Pre-Failure Peak-Overshoot Residual

Before the experimental peak strain, the fitter also penalizes simulated stress
that exceeds the experimental peak stress. It is evaluated for:

$$
\varepsilon_m
<
0.90\,\varepsilon_{\mathrm{peak,exp}}.
$$

The residual is:

$$
r_{\mathrm{overshoot},m}
=
100
\max
\left(
0,
\frac{
\sigma_{\mathrm{sim},m}
-
\sigma_{\mathrm{peak,exp}}
}{
\left|\sigma_{\mathrm{peak,exp}}\right|
}
\right).
$$

This term prevents an early artificial simulated peak before the experimental
rupture point. Mechanically, it keeps the fitted loading path from storing and
releasing too much branch stress before the measured failure strain.

#### Initial Loading Overshoot Residual

The initial loading window is:

$$
0
<
\varepsilon_i
<
0.05.
$$

In this window the fitter checks the spring and the sum of all non-slacked
Maxwell branches. Let $\mathcal{A}$ contain the indices of branches with
zero slack strain. The predicted intact initial-loading stress is:

$$
\sigma_{\mathrm{early},i}
=
K_0\varepsilon_i
+
\sum_{j\in\mathcal{A}}
\eta_j|\dot{\varepsilon}|
\left[
1-\exp\!\left(-\frac{K_j\varepsilon_i}{\eta_j|\dot{\varepsilon}|}\right)
\right].
$$

Each term is the same constant-rate Maxwell solution used previously for the
single non-slacked branch. The sum follows the parallel mechanical layout;
it does not introduce an additional constitutive law. Source:
[early_loading_overshoot_residuals in fitter.py](fitter.py).

For early points with nonnegative measured stress:

$$
\sigma_{\mathrm{exp},i}
\ge
0,
$$

the residual is:

$$
r_{\mathrm{early},i}
=
60
\max
\left(
0,
\frac{
\sigma_{\mathrm{early},i}
-
1.25\,\sigma_{\mathrm{exp},i}
}{
\sigma_{\mathrm{scale}}
}
\right).
$$

This penalizes an early simulated overshoot larger than $25\%$ above the
measured initial-loading stress. It is a fitter residual only and does not
change the simulator mechanics.

#### Direct Early Break Stress-Scale Residual

The earliest allowed break strain is:

$$
\varepsilon_{\min}
=
0.05.
$$

The measured stress magnitude at that strain is:

$$
\sigma_{0.05}
=
\left|
\sigma_{\mathrm{exp}}(0.05)
\right|.
$$

The experimental peak stress is:

$$
\sigma_{\mathrm{peak,exp}}
=
\max_m \sigma_{\mathrm{exp},m}.
$$

The spring branch rupture stress scale is:

$$
\sigma_{c,a}
=
\text{fitted spring-branch rupture stress scale}.
$$

For each non-slacked Maxwell branch, the rupture stress scale is:

$$
\sigma_{c,0}
=
\text{fitted non-slacked Maxwell branch rupture stress scale}.
$$

The rupture rate law is:

$$
k_{\mathrm{off}}
=
k_0
\exp
\left(
\frac{|\sigma|}{\sigma_c}
\right).
$$

For a fixed branch stress $\sigma$, a smaller $\sigma_c$ increases:

$$
\frac{|\sigma|}{\sigma_c},
$$

which increases:

$$
k_{\mathrm{off}}.
$$

The fitter therefore applies a direct residual to the fitted rupture stress
scales that can control breakage before $\varepsilon_{\min}$. For the spring
branch:

$$
r_{\sigma,a}
=
100
\max
\left(
0,
\log
\frac{
\sigma_{0.05}
}{
\sigma_{c,a}
}
\right).
$$

For every non-slacked Maxwell branch, the same residual below is applied
independently. The subscript 0 denotes any one of these initially active paths:

$$
r_{\sigma,0}
=
100
\max
\left(
0,
\log
\frac{
\sigma_{0.05}
}{
\sigma_{c,0}
}
\right).
$$

If:

$$
\sigma_{c,a}<\sigma_{0.05},
$$

then:

$$
r_{\sigma,a}>0
$$

and the least-squares cost decreases when $\sigma_{c,a}$ increases. The same
rule applies to $\sigma_{c,0}$. This gives the optimizer direct pressure on
the fitted rupture stress scales instead of waiting for a recorded break strain
from the simulator.

The spring and every non-slacked Maxwell rupture stress scale also use the
trace-specific optimizer upper bound:

$$
\sigma_{c,a}
\le
\sigma_{\mathrm{peak,exp}},
\qquad
\sigma_{c,0}
\le
\sigma_{\mathrm{peak,exp}}.
$$

So the direct early residual pushes $\sigma_{c,a}$ and $\sigma_{c,0}$ up
when they are below $\sigma_{0.05}$, while the optimizer bound prevents them
from exceeding the peak stress recorded in the same experiment.

For each Maxwell branch with positive slack strain, the fitted rupture stress
scale is bounded directly by the optimizer:

$$
10^{-3}
\le
\sigma_{c,j}
\le
\sigma_{\mathrm{peak,exp}}.
$$

Here $\sigma_{c,j}$ is the rupture stress scale of recruited Maxwell branch
$j$. The lower bound is $10^{-3}$ in the same stress units used by the
experimental stress. The upper bound is the peak stress recorded in the same
experimental curve. These are bounds on the optimizer variables, so the
least-squares optimizer cannot test recruited-branch $\sigma_{c,j}$ values
outside this interval.

#### Minimum Maxwell Time-Scale Residual

For Maxwell branch $j$, the natural relaxation time is:

$$
\tau_j
=
\frac{\eta_j}{K_j}.
$$

Here $K_j$ is the fitted stiffness of branch $j$, and $\eta_j$ is the
fitted viscosity of branch $j$. The fitter also computes an experimental time
step scale:

$$
\Delta t_{\min}
=
\text{time step associated with the experimental strain spacing used by the fit}.
$$

No penalty is applied while:

$$
\tau_j
\ge
\Delta t_{\min}.
$$

If a branch relaxes faster than that experimental time scale, the residual is:

$$
r_{\tau\min,j}
=
30
\max
\left(
0,
\log
\frac{
\Delta t_{\min}
}{
\tau_j
}
\right).
$$

Equivalently:

$$
r_{\tau\min,j}
=
30
\max
\left(
0,
\log
\frac{
K_j\Delta t_{\min}
}{
\eta_j
}
\right).
$$

This is a fitting residual only. It discourages a fitted dashpot from becoming
so small that the branch relaxes within less than one experimental time step.
It does not change the simulator mechanics.

#### Active-Time Maxwell Upper Time-Scale Residual

The minimum time-scale residual above prevents a branch from relaxing faster
than the experimental time resolution. The upper time-scale residual does the
opposite: it discourages a fitted dashpot from becoming so large that the
Maxwell branch behaves almost like a purely elastic spring over the time that
branch is actually active.

For Maxwell branch $j$:

$$
\tau_j
=
\frac{\eta_j}{K_j}.
$$

Here:

$$
K_j
=
\text{fitted branch stiffness},
$$

$$
\eta_j
=
\text{fitted branch viscosity},
$$

$$
\tau_j
=
\text{branch relaxation time}.
$$

Because strain is dimensionless, $K_j$ has stress units, $\eta_j$ has
stress-time units, and $\tau_j$ has time units.

The simulator's active Maxwell update has the form:

$$
\sigma_j(t+\Delta t)
=
\eta_j\dot{\varepsilon}
+
\left[
\sigma_j(t)
-
\eta_j\dot{\varepsilon}
\right]
\exp
\left(
-
\frac{K_j}{\eta_j}
\Delta t
\right).
$$

For a branch that has just become active with zero branch stress and then sees
constant imposed strain rate $\dot{\varepsilon}$, the continuous solution is:

$$
\sigma_j(t)
=
\eta_j\dot{\varepsilon}
\left[
1
-
\exp
\left(
-
\frac{K_j}{\eta_j}t
\right)
\right].
$$

Using:

$$
\tau_j
=
\frac{\eta_j}{K_j},
$$

this becomes:

$$
\sigma_j(t)
=
K_j\tau_j\dot{\varepsilon}
\left[
1
-
\exp
\left(
-
\frac{t}{\tau_j}
\right)
\right].
$$

If the same branch acted as a purely elastic spring over the same strain
increment, then:

$$
\sigma_{\mathrm{elastic},j}(t)
=
K_j\varepsilon(t)
=
K_j\dot{\varepsilon}t.
$$

Therefore the fraction of purely elastic behavior is:

$$
F_j(t)
=
\frac{
\sigma_j(t)
}{
\sigma_{\mathrm{elastic},j}(t)
}
=
\frac{
\tau_j
}{
t
}
\left[
1
-
\exp
\left(
-
\frac{t}{\tau_j}
\right)
\right].
$$

If the relaxation time is exactly five times the time being checked:

$$
\tau_j
=
5t,
$$

then:

$$
F(5)
=
5
\left(
1
-
e^{-1/5}
\right).
$$

The previous fitter rule used $20$ times the full peak time. That
allowed:

$$
F(20)
=
20
\left(
1
-
e^{-1/20}
\right)
\approx
0.975.
$$

So a branch could be inside the no-penalty region while still behaving about
$97.5\%$ like a purely elastic spring. Consequently, the earlier residual could be satisfied by an approximately
piecewise-linear fitted response.

The current rule uses the time that each branch was actually active before the
experimental peak. Define the branch recruitment strain:

$$
\varepsilon_{\mathrm{rec},j}
=
\begin{cases}
0, & c_j=0,\\
c_j, & c_j>0.
\end{cases}
$$

Here zero-slack indices include all initially active Maxwell branches, and
$\varepsilon_{\mathrm{slack},j}$ is the fixed detected slack strain for each
slack branch $j$. The branch-active time before the experimental peak is:

$$
t_{j,\mathrm{active}}
=
\max
\left(
\frac{
\varepsilon_{\mathrm{peak,exp}}
-
\varepsilon_{\mathrm{rec},j}
}{
\left|\dot{\varepsilon}\right|
},
\Delta t_{\min}
\right).
$$

Here:

$$
\varepsilon_{\mathrm{peak,exp}}
=
\text{experimental peak strain},
$$

$$
\dot{\varepsilon}
=
\text{imposed strain rate},
$$

$$
\Delta t_{\min}
=
\text{experimental time-step scale used by the fitter}.
$$

The $\Delta t_{\min}$ floor prevents a zero or negative denominator for a
branch whose slack strain is at or after the experimental peak.

The no-penalty limit is now:

$$
\tau_j
\le
5t_{j,\mathrm{active}}.
$$

With the factor $5$:

$$
F(5)
=
5
\left(
1
-
e^{-1/5}
\right)
\approx
0.906.
$$

So the no-penalty region still allows a branch to be mostly elastic, but no
longer allows the dashpot to be so inactive that the branch is about
$97.5\%$ elastic over its relevant loading time.

The residual is:

$$
r_{\tau\max,j}
=
30
\max
\left(
0,
\log
\frac{
\tau_j
}{
5t_{j,\mathrm{active}}
}
\right).
$$

Thus:

$$
\tau_j
\le
5t_{j,\mathrm{active}}
\Rightarrow
r_{\tau\max,j}
=
0,
$$

and:

$$
\tau_j
>
5t_{j,\mathrm{active}}
\Rightarrow
r_{\tau\max,j}
>
0.
$$

This is only a fitting residual. It does not change the Maxwell update, branch
recruitment, slack mechanics, or rupture mechanics.

Numerical example:

$$
\varepsilon_{\mathrm{peak,exp}}
=
1.9,
\qquad
\varepsilon_{\mathrm{rec},j}
=
1.2,
\qquad
\left|\dot{\varepsilon}\right|
=
0.5~\mathrm{s}^{-1}.
$$

Then:

$$
t_{j,\mathrm{active}}
=
\frac{1.9-1.2}{0.5}
=
1.4~\mathrm{s}.
$$

The current no-penalty limit is:

$$
5t_{j,\mathrm{active}}
=
7~\mathrm{s}.
$$

If the fitted branch has:

$$
K_j=2,
\qquad
\eta_j=100,
$$

then:

$$
\tau_j
=
\frac{100}{2}
=
50~\mathrm{s}.
$$

The residual is:

$$
r_{\tau\max,j}
=
30
\log
\left(
\frac{50}{7}
\right)
\approx
58.9.
$$

That fitted branch is penalized because its dashpot time scale is too long for
the time that branch was available to affect the measured curve.

#### Slope Residual

The fitter compares the local stress-strain slopes:

$$
r_{\mathrm{slope},m}
=
\frac{
\left(d\sigma_{\mathrm{sim}}/d\varepsilon\right)_m
-
\left(d\sigma_{\mathrm{exp}}/d\varepsilon\right)_m
}{
K_{\mathrm{slope}}
}.
$$

The slope scale is:

$$
K_{\mathrm{slope}}
=
\operatorname{percentile}_{90}
\left(
\left|
\frac{d\sigma_{\mathrm{exp}}}{d\varepsilon}
\right|
\right).
$$

This term pushes the fitted curve toward the measured local shape.

#### Branch-Break And Recruitment Targets

The measured local slope is:

$$
S_m
=
\left(
\frac{d\sigma_{\mathrm{exp}}}{d\varepsilon}
\right)_m.
$$

The slope change is:

$$
\Delta S_m
=
S_{m+1}-S_m.
$$

A large negative $\Delta S_m$ marks a measured stiffness-loss region. The
fitter uses that strain as a branch-break target:

$$
\varepsilon_{\mathrm{break},j}
\approx
\varepsilon_m.
$$

A large positive $\Delta S_m$ marks a measured stiffness-gain region. The
fitter uses that strain as a recruitment target:

$$
\varepsilon_{\mathrm{recruit},j}
\approx
\varepsilon_m.
$$

For downward-slope targets, the fitter also compares the measured local stress
loss with the simulated stress drop near branch-break events.

`fitter.py` passes an additional merged break-target list to the fitter. The
list comes from two separate detectors.

The first detector uses the slope change computed from points $i-L$, $i$,
and $i+L$:

$$
\Delta S_i=S_i^+-S_i^-.
$$

A downward index $i$ enters the break-target list when at least two of the
next three checked slope changes are negative:

$$
\#\left\{
r\in\{0,1,2\}
:
\Delta S_{i+r}<0
\right\}
\ge
2.
$$

The second detector uses raw measured stress drops between neighboring
experimental points in the original measured point order. The measured
sequence is:

$$
\left(t_m,\varepsilon_m,\sigma_m\right).
$$

Define:

$$
D_m
=
\sigma_m-\sigma_{m+1}.
$$

A raw stress-drop candidate is kept when:

$$
D_m>0,
\qquad
D_m\ge D_{m-1},
\qquad
D_m>D_{m+1}.
$$

The raw stress drop must also be large relative to the nearby measured stress
values. For a raw drop at measured interval $m$, define the nearby measured
index set:

$$
W_{m,L}
=
\left\{
k:
\max(0,m-L)
\le
k
\le
\min(n-1,m+L)
\right\}.
$$

The local stress scale is:

$$
\sigma_{\mathrm{avg},L,m}
=
\frac{1}{|W_{m,L}|}
\sum_{k\in W_{m,L}}
\left|\sigma_k\right|.
$$

The raw-drop threshold is:

$$
D_m
\ge
q_{\mathrm{raw}}\,
\sigma_{\mathrm{avg},L,m},
$$

where:

$$
q_{\mathrm{raw}}=0.10.
$$

This threshold applies only to raw stress-drop candidates. The $\Delta S_i$
detector remains separate. A raw adjacent stress decrease is not kept as a
break target unless it is at least $10\%$ of the surrounding local stress
scale.

The raw-drop target strain is:

$$
\varepsilon_{D,m}
=
\frac{
\varepsilon_m+\varepsilon_{m+1}
}{2}.
$$

The two candidate lists are merged with an experimental spacing rule:

$$
\Delta\varepsilon_{\min}
=
3\,\Delta\varepsilon_{\mathrm{median}},
$$

where:

$$
\Delta\varepsilon_{\mathrm{median}}
=
\operatorname{median}
\left(
\left|
\varepsilon_{m+1}-\varepsilon_m
\right|
\right),
$$

with zero spacings ignored. If two candidates satisfy:

$$
\left|
\varepsilon_a-\varepsilon_b
\right|
<
\Delta\varepsilon_{\min},
$$

they are treated as duplicate evidence for one visible break target. After
merging, the fitter treats every target in the same way. The source label is
only written for diagnosis in `detected_break_strains.csv`.

Merged break targets in the initial loading range are excluded from the break
evidence list:

$$
\varepsilon_{\mathrm{down},q}
<
0.05
\quad
\Rightarrow
\quad
\text{exclude from the visible break-target list}.
$$

The fitter aligns simulated break events to these visible measured break
targets. The break-event list includes both the spring branch and all Maxwell
branches:

$$
\mathcal{B}_{\mathrm{sim}}
=
\{\varepsilon_{\mathrm{break},a}\}
\cup
\{\varepsilon_{\mathrm{break},j}\}_{j=1}^{n_b}.
$$

For a detected downward event at strain $\varepsilon_{\mathrm{down},q}$, the
break-alignment residual is:

$$
r_{\mathrm{break},q}^{(\Delta S)}
=
3
\frac{
\min_{\varepsilon_b\in\mathcal{B}_{\mathrm{sim}}}
\left|
\varepsilon_b-\varepsilon_{\mathrm{down},q}
\right|
}{
\varepsilon_{\mathrm{event\ scale}}
}.
$$

The event scale is the same scale used by the existing event-alignment
residual:

$$
\varepsilon_{\mathrm{event\ scale}}
=
\max
\left(
0.05\,\varepsilon_{\mathrm{peak,exp}},
5\,d\varepsilon,
10^{-12}
\right).
$$

This residual changes only the fit objective. It does not change the simulated
spring branch, Maxwell branches, slack recruitment rule, or Bell-type rupture
law.

For the same visible break target, the fitter also discourages a simulated
stress drop that is larger than the measured local stress drop. Define the
measured drop near the target as:

$$
\Delta\sigma_{\mathrm{exp},q}
=
\max
\left(
0,
\max_{\varepsilon_m\ \mathrm{near}\ \varepsilon_{\mathrm{down},q}}
\left[
\sigma_{\mathrm{exp},m}
-
\sigma_{\mathrm{exp},m+1}
\right]
\right).
$$

Let $\varepsilon_{\mathrm{break,sim},q}$ be the simulated break event nearest
to $\varepsilon_{\mathrm{down},q}$. If that simulated break is close enough:

$$
\left|
\varepsilon_{\mathrm{break,sim},q}
-
\varepsilon_{\mathrm{down},q}
\right|
\le
\varepsilon_{\mathrm{event\ scale}},
$$

then the break-drop residual is:

$$
r_{\mathrm{drop},q}^{(\Delta S)}
=
20
\max
\left(
0,
\frac{
\Delta\sigma_{\mathrm{sim},q}
-
\Delta\sigma_{\mathrm{exp},q}
}{
\sigma_{\mathrm{scale}}
}
\right).
$$

If no simulated break event is close enough, the residual for that same target
is:

$$
r_{\mathrm{drop},q}^{(\Delta S)}
=
20.
$$

This keeps one residual entry for every visible break target. That is required
because nonlinear least squares needs the residual vector length to stay fixed:

$$
r(x)\in\mathbb{R}^{M}
\quad
\text{with the same }M\text{ for every fitted parameter vector }x.
$$

#### Smooth-Relaxation Residual

The fitter also uses the same $\Delta S_i$ calculation to identify measured
regions where the curve loses slope smoothly over neighboring points without
treating that region as a visible break target. This is meant to discourage a
fit that stays almost perfectly linear between branch breaks when the measured
curve is smoothly bending downward.

This term is based on finite differences from measured stress-strain data
[5,6], and it enters the same nonlinear least-squares objective as the other
fitter residuals [4].

For one checked center point $k$, the left slope from point $k-L$ to point
$k$ is:

$$
S_k^-
=
\frac{
\sigma_k-\sigma_{k-L}
}{
\varepsilon_k-\varepsilon_{k-L}
}.
$$

The right slope from point $k$ to point $k+L$ is:

$$
S_k^+
=
\frac{
\sigma_{k+L}-\sigma_k
}{
\varepsilon_{k+L}-\varepsilon_k
}.
$$

The slope change is:

$$
\Delta S_k
=
S_k^+-S_k^-.
$$

The symbol $L$ is the number of measured-point index steps from the center
point to each endpoint used in the slope calculation.

```mermaid
flowchart LR
    A["point k-L<br/>strain epsilon_(k-L)<br/>stress sigma_(k-L)"]
    B["center point k<br/>strain epsilon_k<br/>stress sigma_k"]
    C["point k+L<br/>strain epsilon_(k+L)<br/>stress sigma_(k+L)"]
    D["Delta S_k = S_k^+ - S_k^-"]

    A -- "left slope S_k^-<br/>(point k-L to point k)" --> B
    B -- "right slope S_k^+<br/>(point k to point k+L)" --> C
    B --> D
```

A negative value means the right-side slope is lower than the left-side slope:

$$
\Delta S_k<0
\quad
\Rightarrow
\quad
S_k^+<S_k^-.
$$

That condition alone is not enough, because one checked center point can be
affected by point-to-point measurement variation. The implementation therefore
checks neighboring center points.

The smooth-relaxation neighborhood radius is fixed at:

$$
R=1.
$$

For center point $i$, this means the checked center points are:

$$
i-1,\quad i,\quad i+1.
$$

Each of those three center points has its own slope change:

$$
\Delta S_{i-1},
\quad
\Delta S_i,
\quad
\Delta S_{i+1}.
$$

```mermaid
flowchart LR
    A["center i-1<br/>Delta S_(i-1)"]
    B["center i<br/>Delta S_i"]
    C["center i+1<br/>Delta S_(i+1)"]
    D["accept smooth-relaxation center<br/>when at least 2 of 3 are negative"]

    A --> D
    B --> D
    C --> D
```

The measured curve must satisfy:

$$
\#\left\{
k\in\{i-1,i,i+1\}
:
\Delta S_{\mathrm{exp},k}<0
\right\}
\ge
2.
$$

The arithmetic average over those three measured values must also be negative:

$$
\overline{\Delta S}_{\mathrm{exp},i}
=
\frac{
\Delta S_{\mathrm{exp},i-1}
+
\Delta S_{\mathrm{exp},i}
+
\Delta S_{\mathrm{exp},i+1}
}{3}
<
0.
$$

These two requirements mean that the region is treated as a smooth measured
loss of slope only when the slope decrease is visible across the local
three-center neighborhood.

The smooth-relaxation residual applies away from visible break targets detected
from $\Delta S_i$ or raw stress drops. Define the measured-point strain
spacing:

$$
\Delta\varepsilon_m
=
\left|
\varepsilon_{m+1}-\varepsilon_m
\right|.
$$

The break-target skip distance is:

$$
\Delta\varepsilon_{\mathrm{skip}}
=
3\,
\operatorname{median}
\left(
\Delta\varepsilon_m
\right),
$$

using only finite positive values of $\Delta\varepsilon_m$. For any detected
downward event $\varepsilon_{\mathrm{down},q}$, a checked center $i$ is
excluded from the smooth-relaxation residual only when the center strain is
close to that downward event:

$$
\left|
\varepsilon_i-\varepsilon_{\mathrm{down},q}
\right|
\le
\Delta\varepsilon_{\mathrm{skip}}
\quad
\Rightarrow
\quad
\text{skip smooth-relaxation residual at center }i.
$$

The full $L$-window span used to compute $\Delta S_{i-1}$, $\Delta S_i$,
and $\Delta S_{i+1}$ is not used for this skip decision. This prevents one
visible break target from suppressing the smooth-relaxation residual over a
wide strain interval.

This separation matters mathematically:

$$
\text{near visible break target}
\Rightarrow
\text{use break-alignment residual},
$$

while:

$$
\text{away from visible break target and smoothly decreasing slope}
\Rightarrow
\text{use smooth-relaxation residual}.
$$

For an accepted smooth-relaxation center, the simulated slope-change average is:

$$
\overline{\Delta S}_{\mathrm{sim},i}
=
\frac{
\Delta S_{\mathrm{sim},i-1}
+
\Delta S_{\mathrm{sim},i}
+
\Delta S_{\mathrm{sim},i+1}
}{3}.
$$

The slope scale used to nondimensionalize the residual is:

$$
K_{\mathrm{scale}}
=
\frac{
\sigma_{\mathrm{scale}}
}{
\varepsilon_{\mathrm{scale}}
}.
$$

Here:

$$
\sigma_{\mathrm{scale}}
=
\max_m|\sigma_{\mathrm{exp},m}|,
$$

and:

$$
\varepsilon_{\mathrm{scale}}
=
\max
\left(
\left|\varepsilon_{\mathrm{peak,exp}}\right|,
d\varepsilon,
10^{-12}
\right).
$$

The residual is:

$$
r_{\mathrm{smooth},i}
=
10
\frac{
\overline{\Delta S}_{\mathrm{sim},i}
-
\overline{\Delta S}_{\mathrm{exp},i}
}{
K_{\mathrm{scale}}
}.
$$

If the simulated curve is too linear in a measured smooth-relaxation region,
then:

$$
\overline{\Delta S}_{\mathrm{sim},i}
\approx
0,
\qquad
\overline{\Delta S}_{\mathrm{exp},i}
<
0,
$$

so this residual is positive and increases the least-squares cost. Matching
the residual requires the simulated curve to reproduce the measured smooth
loss of slope.

The decision path is:

```mermaid
flowchart TD
    A["checked center i"]
    B["compute Delta S_(i-1), Delta S_i, Delta S_(i+1)<br/>using points k-L, k, and k+L"]
    C{"at least 2 of 3<br/>measured Delta S values are negative?"}
    D{"average measured<br/>Delta S is negative?"}
    E{"center strain within<br/>3 median spacings of<br/>a visible break target?"}
    F["add smooth-relaxation residual"]
    G["skip smooth-relaxation residual"]

    A --> B
    B --> C
    C -- "no" --> G
    C -- "yes" --> D
    D -- "no" --> G
    D -- "yes" --> E
    E -- "yes" --> G
    E -- "no" --> F
```

This is a fitter-only term. It does not change the Maxwell equation, the
branch recruitment rule, the branch break rule, or any simulator mechanics.

---

### Peak And Failure Residuals

The peak-strain residual is:

$$
r_{\varepsilon_{\mathrm{peak}}}
=
500
\frac{
\varepsilon_{\mathrm{peak,sim}}
-
\varepsilon_{\mathrm{peak,exp}}
}{
\max
\left(
\left|
\varepsilon_{\mathrm{peak,exp}}
\right|,
\Delta\varepsilon,
10^{-12}
\right)
}.
$$

The peak-stress residual is:

$$
r_{\sigma_{\mathrm{peak}}}
=
500
\frac{
\sigma_{\mathrm{peak,sim}}
-
\sigma_{\mathrm{peak,exp}}
}{
\sigma_{\mathrm{scale}}
}.
$$

The final-stress residual compares the last fitted point of the simulated and
experimental clipped curves:

$$
r_{\sigma_{\mathrm{final}}}
=
150
\frac{
\sigma_{\mathrm{sim},M}
-
\sigma_{\mathrm{exp},M}
}{
\sigma_{\mathrm{scale}}
}.
$$

Here $M$ is the last measured point used in the fit. When the input curve is
clipped at peak stress, this term helps the fitted curve end near the measured
rupture stress rather than matching only the earlier loading shape.

The fitter compares a simulated failure point to the experimental peak. If the
simulator reaches literal complete failure, the simulated failure strain is:

$$
\varepsilon_{\mathrm{fail,fit}}
=
\varepsilon_{\mathrm{failure,sim}}.
$$

If literal complete failure is not reached, the fitter uses the latest actual
break event only after the simulated branch system is already near complete
failure. The spring-branch condition is:

$$
B_a=1,
$$

where $B_a$ is the spring branch broken flag: $B_a=1$ means the spring
branch has broken, and $B_a=0$ means it has not broken.

The Maxwell-branch condition is:

$$
U_b=n_b-B_b\le1,
$$

where $n_b$ is the number of Maxwell branches, $B_b$ is the number of
broken Maxwell branches, and $U_b$ is the number of unbroken Maxwell
branches. Therefore $U_b\le1$ means at most one Maxwell branch remains
unbroken.

Only when:

$$
B_a=1
\quad
\text{and}
\quad
U_b\le1
$$

does the fitter use the latest actual break event as an effective fitting
point:

$$
\mathcal{B}
=
\left\{
\varepsilon_{\mathrm{break},a}
\right\}
\cup
\left\{
\varepsilon_{\mathrm{break},j}
:
j=1,\ldots,n_b
\right\}.
$$

After removing non-finite values:

$$
\varepsilon_{\mathrm{fail,fit}}
=
\max\mathcal{B}.
$$

The corresponding stress is the simulated stress immediately before that
latest break:

$$
\sigma_{\mathrm{fail,fit}}
=
\sigma_{\mathrm{sim}}
\left(
\varepsilon_{\mathrm{fail,fit}}^-
\right).
$$

The superscript $(-)$ means the stress value just before the break event, not
the post-drop value. This is only a fitter residual definition. It does not
declare that the material physically failed at the effective point, and it does
not change the simulator mechanics.

If literal complete failure is not reached and either $B_a\ne1$ or $U_b>1$,
there is no effective break point. In that case the fitter keeps the hard
missing-failure stress penalty:

$$
r_{\sigma_{\mathrm{before\ failure}}}=100.
$$

This keeps the missing-failure pressure active when only an isolated branch
break has occurred.

The failure-strain residual is:

$$
r_{\varepsilon_{\mathrm{failure}}}
=
140
\frac{
\varepsilon_{\mathrm{fail,fit}}
-
\varepsilon_{\mathrm{peak,exp}}
}{
\max
\left(
\left|
\varepsilon_{\mathrm{peak,exp}}
\right|,
\Delta\varepsilon,
10^{-12}
\right)
}.
$$

The failure-stress residual is:

$$
r_{\sigma_{\mathrm{before\ failure}}}
=
100
\frac{
\sigma_{\mathrm{fail,fit}}
-
\sigma_{\mathrm{peak,exp}}
}{
\sigma_{\mathrm{scale}}
}.
$$

The acceptance check still uses the simulator's literal complete-failure strain
when that strain exists:

$$
0.90\,\varepsilon_{\mathrm{peak,exp}}
\le
\varepsilon_{\mathrm{failure,sim}}
\le
1.15\,\varepsilon_{\mathrm{peak,exp}}.
$$

When literal complete failure exists, the accepted stress-before-failure window
is:

$$
0.90\,\sigma_{\mathrm{peak,exp}}
\le
\sigma_{\mathrm{before\ failure,sim}}
\le
1.10\,\sigma_{\mathrm{peak,exp}}.
$$

---

### Branch-Failure Acceptance

The total branch count is:

$$
B_{\mathrm{total}}
=
1+n_b,
$$

where the $1$ is the spring branch and $n_b$ is the number of Maxwell
branches.

Let:

$$
B_a
=
\mathbf{1}\!\left(\varepsilon_{\mathrm{break},a}\text{ exists}\right)
$$

and:

$$
B_b
=
\sum_{j=1}^{n_b}
\mathbf{1}\!\left(\varepsilon_{\mathrm{break},j}\text{ exists}\right).
$$

The number of unbroken Maxwell branches is:

$$
U_b
=
n_b-B_b.
$$

The branch-count pressure is multiplied by the average positive stress excess
before the experimental peak. For measured point $m$, let
$\varepsilon_m$ be the measured strain, $\sigma_{\mathrm{exp},m}$ be the
measured stress, and $\sigma_{\mathrm{sim},m}$ be the simulated stress
interpolated at the same strain. Let $\varepsilon_p$ be the experimental peak
strain. The number of measured points at or before the experimental peak is:

$$
M_p
=
\left|
\left\{
m:\varepsilon_m\le\varepsilon_p
\right\}
\right|.
$$

The normalized average positive stress excess is:

$$
\overline{\delta\sigma}_{+}
=
\frac{1}{M_p}
\sum_{\varepsilon_m\le\varepsilon_p}
\max
\left(
0,
\frac{
\sigma_{\mathrm{sim},m}
-
\sigma_{\mathrm{exp},m}
}{
\sigma_{\mathrm{scale}}
}
\right).
$$

If the simulation is not above the experiment before the peak, then:

$$
\overline{\delta\sigma}_{+}=0.
$$

The strong branch-failure residual is:

$$
r_{B,\mathrm{accept}}
=
80
\overline{\delta\sigma}_{+}
\frac{
\left(1-B_a\right)
+
\max\left(0,U_b-1\right)
}{
B_{\mathrm{total}}
}.
$$

This residual is zero when the spring branch has broken and at most one Maxwell
branch remains unbroken. It is also zero when the simulated curve is not above
the measured curve before the experimental peak, because an additional break
would reduce stress where the simulated stress is already low enough.

The weaker completion residual is:

$$
r_{B,\mathrm{complete}}
=
15
\overline{\delta\sigma}_{+}
\max
\left(
0,
1-
\frac{B_a+B_b}{B_{\mathrm{total}}}
\right).
$$

The near-complete branch gate is satisfied when the following holds; the
other peak, failure, and curve-quality acceptance checks still apply:

$$
B_a=1
\qquad
\text{and}
\qquad
U_b\le1.
$$

For fits where `fitter.py` supplies the branch list, the expected total break
count is tied to the same accepted recruitment-index set $\mathcal{U}_L$:

$$
N_{\mathrm{up}}(L)
=
\left|\mathcal{U}_L\right|,
$$

and:

$$
N_{\mathrm{rec}}(L)=N_{\mathrm{up}}(L).
$$

The accepted downward count determines the non-slacked Maxwell count:

$$
N_{\mathrm{ns}}(L)
=\max\!\left(1,N_{\mathrm{down}}(L)-N_{\mathrm{up}}(L)-1\right),
\qquad
B_{\mathrm{target}}(L)=1+N_{\mathrm{ns}}(L)+N_{\mathrm{up}}(L).
$$

At least one non-slacked Maxwell branch is retained. The spring contributes
one path and is not counted again as an extra Maxwell branch. The experimental
break list is not truncated to a branch count chosen from recruitment alone.

If fewer downward deflections are visible, the remaining breaks can be counted
as unresolved terminal breaks:

$$
N_{\mathrm{terminal}}(L)
=
\max
\left(
0,
B_{\mathrm{target}}(L)-N_{\mathrm{down}}(L)
\right).
$$

The terminal count residual is currently disabled:

$$
r_{\mathrm{terminal}}
=
0
\frac{
N_{\mathrm{break\ near\ peak,sim}}
-
N_{\mathrm{terminal}}(L)
}{
\max\!\left(B_{\mathrm{target}}(L),1\right)
}.
$$

Here $N_{\mathrm{break\ near\ peak,sim}}$ would be the number of simulated
break events whose strain is within $\varepsilon_{\mathrm{event\ scale}}$ of
$\varepsilon_{\mathrm{peak,exp}}$. Because the weight is zero, this term does
not currently affect the fit. Unresolved terminal break counts can still be
reported in study outputs, but the fitter no longer forces the unresolved
branches to break near the experimental peak.

For a $25$-total-branch fit, this means:

$$
B_a=1,
\qquad
B_b\ge23
\quad
\text{out of }24\text{ Maxwell branches}.
$$

For a $250$-total-branch fit, this means:

$$
B_a=1,
\qquad
B_b\ge248
\quad
\text{out of }249\text{ Maxwell branches}.
$$

The diagnostic fields written to `optimizer_result.json` and to failed-fit
messages use the same definitions. For example, if a rejected study fit
reports:

$$
B_b=25,
\qquad
n_b=27,
$$

then the unbroken Maxwell branch count is:

$$
U_b
=
n_b-B_b
=
27-25
=
2.
$$

The near-complete branch gate requires:

$$
B_a=1
\qquad
\text{and}
\qquad
U_b\le1.
$$

So if $B_a=1$ and $U_b=2$, the fit is one Maxwell branch break short of
the gate:

$$
\text{additional Maxwell breaks needed}
=
\max(0,U_b-1)
=
1.
$$

The diagnostics also report whether the effective failure residual is active.
It is active when either complete simulated failure exists or the near-complete
branch gate is already satisfied. If $U_b=2$, the missing-failure pressure
remains active.

For fits where `fitter.py` supplies the branch list, the diagnostics
additionally report:

$$
N_{\mathrm{terminal}}(L)
=
\max
\left(
0,
B_{\mathrm{target}}(L)-N_{\mathrm{down}}(L)
\right),
$$

and the terminal residual weight. The current terminal residual weight is:

$$
L_{\mathrm{terminal\ weight}}=0,
$$

so this terminal count is diagnostic only unless that weight is deliberately
changed later.

---

### Fit Quality Checks

A saved stress fit must pass these checks:

$$
\left|
\frac{
\varepsilon_{\mathrm{peak,sim}}
-
\varepsilon_{\mathrm{peak,exp}}
}{
\varepsilon_{\mathrm{peak,exp}}
}
\right|
\le
0.10,
$$

$$
\left|
\frac{
\sigma_{\mathrm{peak,sim}}
-
\sigma_{\mathrm{peak,exp}}
}{
\sigma_{\mathrm{peak,exp}}
}
\right|
\le
0.10.
$$

If complete failure is reached, then:

$$
-0.10
\le
\frac{
\varepsilon_{\mathrm{failure,sim}}
-
\varepsilon_{\mathrm{peak,exp}}
}{
\varepsilon_{\mathrm{peak,exp}}
}
\le
0.15.
$$

If complete failure is reached, the stress immediately before complete failure
must also satisfy:

$$
\left|
\frac{
\sigma_{\mathrm{before\ failure,sim}}
-
\sigma_{\mathrm{peak,exp}}
}{
\sigma_{\mathrm{peak,exp}}
}
\right|
\le
0.10.
$$

If complete failure is not reached, the fit can still pass only when the
near-complete branch-failure gate is already satisfied:

$$
B_a=1,
\qquad
U_b\le1.
$$

That exception is for numerical fits where all but at most one Maxwell branch
have broken and the spring branch has broken, but the simulator did not record
the exact all-branches-zero complete-failure strain within the simulated strain
range.

The fit must also beat the flat mean-stress baseline:

$$
R^2
=
1
-
\frac{
\sum_m
\left(
\sigma_{\mathrm{exp},m}
-
\sigma_{\mathrm{sim},m}
\right)^2
}{
\sum_m
\left(
\sigma_{\mathrm{exp},m}
-
\bar{\sigma}_{\mathrm{exp}}
\right)^2
}
>
0,
$$

where:

$$
\bar{\sigma}_{\mathrm{exp}}
=
\frac{1}{M}
\sum_{m=1}^{M}
\sigma_{\mathrm{exp},m}.
$$

The $R^2$ check is only a floor. It does not measure whether the branch
breaks and recruitment events align with measured inflection regions.

---

### Starting Guesses

For stress fits, the fitter uses several starting parameter guesses computed
from the experimental curve. These are initial guesses only; the accepted fit
is still produced by the same mechanical model.

The early stiffness estimate is:

$$
K_{\mathrm{early}}
\approx
\frac{\Delta\sigma}{\Delta\varepsilon}.
$$

The peak secant stiffness is:

$$
K_{\mathrm{peak}}
=
\frac{
\sigma_{\mathrm{peak,exp}}
}{
\varepsilon_{\mathrm{peak,exp}}
}.
$$

The peak time scale is:

$$
\tau_{\mathrm{peak}}
=
\frac{
\varepsilon_{\mathrm{peak,exp}}
}{
\dot{\varepsilon}
}.
$$

The viscosity starting scale follows:

$$
\eta
\sim
K\tau_{\mathrm{peak}}.
$$

For the initial non-slacked Maxwell response, the starting guess uses a shorter
relaxation time:

$$
\tau_{\mathrm{ns,start}}
=
0.30\,\tau_{\mathrm{peak}}.
$$

Therefore, if the combined non-slacked Maxwell starting stiffness is
$K_{\mathrm{ns,total,start}}$, its combined starting viscosity is:

$$
\eta_{\mathrm{ns,total,start}}
=
K_{\mathrm{ns,total,start}}
\left(
0.30\,\tau_{\mathrm{peak}}
\right).
$$

This is only an optimizer starting value. Every fitted Maxwell viscosity
remains independent and subject to its branch bounds.

The start labeled `early SLS sequential recruitment` initializes the spring,
all non-slacked Maxwell branches, and each slack Maxwell branch from the
measured curve. The early SLS calculation below first estimates a combined
non-slacked Maxwell response. Its stiffness and viscosity are divided equally
among the non-slacked branches, preserving the common relaxation time and the
combined initial response before bounds are applied. This equal division is
an initialization assumption only. Each branch is subsequently fitted
independently, including its rupture parameters. These initialization details
are implemented in [early_sls_start_values and sequential_recruitment_start_overrides](fitter.py).

Let:

$$
\varepsilon_{\min}=0.05
$$

be the minimum recruited-branch strain used by the branch-list construction.
Let $(\varepsilon_a,\sigma_a)$ be the measured point closest to:

$$
0.5\varepsilon_{\min},
$$

and let $(\varepsilon_b,\sigma_b)$ be the measured point closest to:

$$
\varepsilon_{\min}.
$$

The spring starting stiffness is first estimated from the early secant:

$$
K_{a,\mathrm{start}}
=
\frac{\sigma_a}{\varepsilon_a}.
$$

If the zeroed early data make this secant non-positive, the starting guess uses
the existing optimizer lower bound for the spring stiffness:

$$
K_{a,\mathrm{start}}
=
K_{a,\min}.
$$

That rule is only for the starting guess. The fitted spring stiffness still
uses the normal optimizer bounds.

For the combined non-slacked Maxwell response, the starting relaxation time is:

$$
\tau_{\mathrm{ns,start}}
=
0.30\,\tau_{\mathrm{peak}}.
$$

For constant imposed strain rate, a Maxwell branch active from strain zero has
stress:

$$
\sigma_{\mathrm{ns,total,start}}(\varepsilon)
=
K_{\mathrm{ns,total,start}}
\tau_{\mathrm{ns,start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{\varepsilon}
{\left|\dot{\varepsilon}\right|\tau_{\mathrm{ns,start}}}
\right)
\right].
$$

The remaining stress at $\varepsilon_b$, after the spring contribution, is:

$$
R_b
=
\sigma_b
-
K_{a,\mathrm{start}}\varepsilon_b.
$$

If:

$$
R_b>0,
$$

then the combined non-slacked Maxwell starting stiffness is:

$$
K_{\mathrm{ns,total,start}}
=
\frac{
R_b
}{
\tau_{\mathrm{ns,start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{\varepsilon_b}
{\left|\dot{\varepsilon}\right|\tau_{\mathrm{ns,start}}}
\right)
\right]
}.
$$

If:

$$
R_b\le0,
$$

then the spring line already matches or exceeds the measured stress at
$\varepsilon_b$. In that case the start solves the two early SLS equations
instead of forcing $K_{a,\mathrm{start}}=\sigma_a/\varepsilon_a$:

$$
\sigma_a
=
K_{a,\mathrm{start}}\varepsilon_a
+
K_{\mathrm{ns,total,start}}A_a,
$$

$$
\sigma_b
=
K_{a,\mathrm{start}}\varepsilon_b
+
K_{\mathrm{ns,total,start}}A_b,
$$

where:

$$
A_a
=
\tau_{\mathrm{ns,start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{\varepsilon_a}
{\left|\dot{\varepsilon}\right|\tau_{\mathrm{ns,start}}}
\right)
\right],
$$

and:

$$
A_b
=
\tau_{\mathrm{ns,start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{\varepsilon_b}
{\left|\dot{\varepsilon}\right|\tau_{\mathrm{ns,start}}}
\right)
\right].
$$

The solved values are:

$$
K_{a,\mathrm{start}}
=
\frac{\sigma_aA_b-\sigma_bA_a}
{\varepsilon_aA_b-\varepsilon_bA_a},
$$

$$
K_{\mathrm{ns,total,start}}
=
\frac{\varepsilon_a\sigma_b-\varepsilon_b\sigma_a}
{\varepsilon_aA_b-\varepsilon_bA_a}.
$$

Then:

$$
\eta_{\mathrm{ns,total,start}}
=
K_{\mathrm{ns,total,start}}\tau_{\mathrm{ns,start}}.
$$

For each non-slacked Maxwell branch, the combined estimate is divided before
the branch bounds are applied:

$$
K_{j,\mathrm{start}}
=
\frac{K_{\mathrm{ns,total,start}}}{N_{\mathrm{ns}}},
\qquad
\eta_{j,\mathrm{start}}
=
K_{j,\mathrm{start}}\tau_{\mathrm{ns,start}}.
$$

Equal initial relaxation times preserve the combined constant-rate Maxwell
response under this split. They are not equality constraints on the fitted
parameters. The early-load estimates used by the other starting guesses are
also divided among the non-slacked branches. The default parameter template
shares its existing non-slacked stiffness and viscosity totals in the same
way; copied rupture values are starting guesses only.

For recruited branches, the start uses the actual recruited-branch strains in
the model branch list. For recruited Maxwell branches sorted by recruitment
strain:

$$
\varepsilon_{c,N_{\mathrm{ns}}+1}
\le
\varepsilon_{c,N_{\mathrm{ns}}+2}
\le
\cdots
\le
\varepsilon_{c,n_b},
$$

branch $j$ uses the section endpoint:

$$
\varepsilon_{q,j}
=
\begin{cases}
\varepsilon_{c,j+1},
&
j<n_b,
\\
\varepsilon_{\mathrm{peak,exp}},
&
j=n_b.
\end{cases}
$$

The active time of branch $j$ over that section is:

$$
t_{j,\mathrm{start}}
=
\frac{
\varepsilon_{q,j}-\varepsilon_{c,j}
}{
\left|\dot{\varepsilon}\right|
}.
$$

The recruited-branch starting relaxation time is:

$$
\tau_{j,\mathrm{start}}
=
0.30\,t_{j,\mathrm{start}}.
$$

The start builds extra no-rupture load capacity gradually through the measured
curve because fitted rupture can later remove stress. The multiplier applied
to the measured experimental stress at $\varepsilon_{q,j}$ is:

$$
w_j
=
\begin{cases}
1,
&
\varepsilon_{\mathrm{peak,exp}}\le\varepsilon_{\min},
\\
1
+
\left(1.5-1\right)
\min
\left(
1,
\max
\left(
0,
\frac{
\varepsilon_{q,j}-\varepsilon_{\min}
}{
\varepsilon_{\mathrm{peak,exp}}-\varepsilon_{\min}
}
\right)
\right),
&
\varepsilon_{\mathrm{peak,exp}}>\varepsilon_{\min}.
\end{cases}
$$

The stress already assigned at $\varepsilon_{q,j}$ before initializing branch
$j$ is:

$$
\sigma_{\mathrm{already},j-1}(\varepsilon_{q,j})
=
K_{a,\mathrm{start}}\varepsilon_{q,j}
+
\sum_{r<j}
K_{r,\mathrm{start}}
\tau_{r,\mathrm{start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{
\varepsilon_{q,j}-\varepsilon_{c,r}
}{
\left|\dot{\varepsilon}\right|\tau_{r,\mathrm{start}}
}
\right)
\right],
$$

where the sum includes only branches that are active at
$\varepsilon_{q,j}$. The remaining stress assigned to branch $j$ is:

$$
\sigma_{\mathrm{target},j}
=
\max
\left(
0,\,
w_j\sigma_{\mathrm{exp}}(\varepsilon_{q,j})
-
\sigma_{\mathrm{already},j-1}(\varepsilon_{q,j})
\right).
$$

The recruited branch starting stiffness is:

$$
K_{j,\mathrm{start}}
=
\frac{
\sigma_{\mathrm{target},j}
}{
\tau_{j,\mathrm{start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{
t_{j,\mathrm{start}}
}{
\tau_{j,\mathrm{start}}
}
\right)
\right]
},
$$

and:

$$
\eta_{j,\mathrm{start}}
=
K_{j,\mathrm{start}}\tau_{j,\mathrm{start}}.
$$

All these starting values are clamped to the same optimizer bounds used during
the fit. The fitted $K_j$, fitted $\eta_j$, fitted $k_0$, and fitted
$\sigma_c$ remain free least-squares parameters inside those bounds.

#### Branch-Specific Rupture Starting Values

The same starting guesses also assign branch-specific rupture starting values
when branch-specific rupture parameters are fitted. For Maxwell branch $j$,
the fitted rupture parameters are:

$$
k_{0,j},
\qquad
\sigma_{c,j}.
$$

Here $k_{0,j}$ is the base rupture rate of Maxwell branch $j$, and
$\sigma_{c,j}$ is the rupture stress scale of Maxwell branch $j$. These
values are starting guesses only. The optimizer still fits $k_{0,j}$ and
$\sigma_{c,j}$ independently.

The detected downward-deflection strains are sorted:

$$
\varepsilon_{\downarrow,0}
\le
\varepsilon_{\downarrow,1}
\le
\cdots
\le
\varepsilon_{\downarrow,M-1},
$$

where $M$ is the number of detected downward-deflection strains. Maxwell
branches are sorted by their recruitment strains. If branch $j$ has rank
$r_j$ in that sorted branch list, where $r_j=0$ is the first Maxwell branch
in the sorted list, the first target index checked for branch $j$ is:

$$
q_j
=
\left\lfloor
\frac{
(r_j+1)M
}{
n_b+1
}
\right\rfloor,
$$

where $n_b$ is the number of Maxwell branches. The starting target break
strain for branch $j$ is the first detected downward-deflection strain at or
after that index that occurs after the branch has been recruited:

$$
\varepsilon_{b,j}^{\mathrm{start}}
=
\varepsilon_{\downarrow,q}
\quad
\text{with}
\quad
\varepsilon_{\downarrow,q}
\ge
\varepsilon_{c,j}
+
\Delta\varepsilon_{\mathrm{sim}}.
$$

Here $\varepsilon_{c,j}$ is the recruitment strain of Maxwell branch $j$,
and $\Delta\varepsilon_{\mathrm{sim}}$ is the simulation strain step. If no
detected downward-deflection strain occurs after branch $j$ is recruited, the
starting target break strain is:

$$
\varepsilon_{b,j}^{\mathrm{start}}
=
\max
\left(
\varepsilon_{\mathrm{peak,exp}},
\varepsilon_{c,j}+\Delta\varepsilon_{\mathrm{sim}}
\right).
$$

For a trial starting value of $K_j$ and $\eta_j$, the starting relaxation
time of branch $j$ is:

$$
\tau_{j,\mathrm{start}}
=
\frac{
\eta_{j,\mathrm{start}}
}{
K_{j,\mathrm{start}}
}.
$$

The starting branch stress at strain $\varepsilon$ is:

$$
\sigma_{j,\mathrm{start}}(\varepsilon)
=
K_{j,\mathrm{start}}
\tau_{j,\mathrm{start}}
\left|\dot{\varepsilon}\right|
\left[
1
-
\exp
\left(
-
\frac{
\varepsilon-\varepsilon_{c,j}
}{
\left|\dot{\varepsilon}\right|\tau_{j,\mathrm{start}}
}
\right)
\right],
$$

for $\varepsilon>\varepsilon_{c,j}$. This is the constant-strain-rate
Maxwell stress used only to build the optimizer starting vector.

The starting rupture stress scale is chosen from the branch stress at the
starting target break strain:

$$
\sigma_{c,j}^{\mathrm{start}}
=
\min
\left(
\sigma_{\mathrm{peak,exp}},
\max
\left(
\sigma_{c,j,\min},
\left|
\sigma_{j,\mathrm{start}}
\left(
\varepsilon_{b,j}^{\mathrm{start}}
\right)
\right|
\right)
\right).
$$

Here $\sigma_{\mathrm{peak,exp}}$ is the experimental peak stress. For the
non-slacked Maxwell branch:

$$
\sigma_{c,0,\min}
=
\left|
\sigma_{\mathrm{exp}}(0.05)
\right|.
$$

For recruited Maxwell branches:

$$
\sigma_{c,j,\min}
=
10^{-3},
\qquad
j\ge1.
$$

The simulator advances the rupture counter for branch $j$ using:

$$
C_j
\leftarrow
C_j
+
k_{\mathrm{off},j}\Delta t,
$$

where $C_j$ is the rupture counter of Maxwell branch $j$, and
$\Delta t$ is the time step. The rupture rate of Maxwell branch $j$ is:

$$
k_{\mathrm{off},j}
=
k_{0,j}
\exp
\left(
\frac{
\left|\sigma_j\right|
}{
\sigma_{c,j}
}
\right).
$$

The branch breaks when:

$$
C_j
\ge
C_{j,\mathrm{break}},
$$

where $C_{j,\mathrm{break}}$ is the deterministic rupture threshold assigned
to branch $j$ from the simulator seed. The starting guess approximates the
counter accumulated from recruitment to the starting target break strain as:

$$
I_j
=
\sum_m
\exp
\left(
\frac{
\left|
\sigma_{j,\mathrm{start}}(\varepsilon_m)
\right|
}{
\sigma_{c,j}^{\mathrm{start}}
}
\right)
\Delta t_m,
$$

where the sum uses simulation-spaced strain points from $\varepsilon_{c,j}$
to $\varepsilon_{b,j}^{\mathrm{start}}$. The starting base rupture rate is:

$$
k_{0,j}^{\mathrm{start}}
=
\frac{
C_{j,\mathrm{break}}
}{
I_j
}.
$$

This makes the initial branch-specific rupture parameters consistent with the
branch's recruitment strain, assigned starting break strain, starting stiffness,
starting viscosity, and deterministic rupture threshold. It changes only the
initial optimizer vector.

Some log labels identify the starting guess that was tried. For example,
`sharp stress rupture 5` and `sharp stress rupture 10` are not mechanical
models. They mean:

$$
\sigma_{c,\mathrm{start}}
=
\frac{\sigma_{\mathrm{scale}}}{5}
$$

or:

$$
\sigma_{c,\mathrm{start}}
=
\frac{\sigma_{\mathrm{scale}}}{10}.
$$

Those starts use different initial $k_0$ and $\sigma_c$ values so the same
model can be tried from different rupture-rate scales.

---

### Corrected Starts After Rejected Fits

When a starting guess produces a rejected fit, the fitter can create corrected
starting values. These corrected starts change only the next initial guess.
They do not change the spring law, Maxwell law, recruitment rule, or
$k_{\mathrm{off}}$ law.

The branch shortfall is:

$$
s_B
=
\frac{
\left(1-B_a\right)
+
\max\left(0,U_b-1\right)
}{
B_{\mathrm{total}}
}.
$$

If no branch breaks:

$$
B_a+B_b=0,
$$

the corrected start uses a much larger $k_0$ and a smaller $\sigma_c$ so
that branch breakage can occur inside the loading time.

If some branches break but the branch-failure gate fails, the gentle corrected
start uses:

$$
k_{0,\mathrm{start}}
=
k_0
\left(
1+2s_B+0.75s_{\mathrm{late}}
\right),
$$

and:

$$
\sigma_{c,\mathrm{start}}
=
\frac{
\sigma_c
}{
1+s_B+0.35s_{\mathrm{late}}
}.
$$

The stronger corrected start uses:

$$
k_{0,\mathrm{start}}
=
k_0
\left(
1+4s_B+1.50s_{\mathrm{late}}
\right),
$$

and:

$$
\sigma_{c,\mathrm{start}}
=
\frac{
\sigma_c
}{
1+2s_B+0.75s_{\mathrm{late}}
}.
$$

When:

$$
q_{\mathrm{break}}
=
\frac{B_a+B_b}{B_{\mathrm{total}}}
\ge
0.85,
$$

the next-start change in $k_0$ is reduced:

$$
M_{k_0,\mathrm{used}}
=
1
+
0.35
\left(
M_{k_0}-1
\right).
$$

When:

$$
q_{\mathrm{break}}\ge0.96
$$

but complete failure is still not reached, the fitter creates one
near-complete continuation. That continuation starts from the same fitted
parameters and allows:

$$
10\times
$$

more residual evaluations than the normal per-start limit. Its cost-improvement
threshold is also reduced from:

$$
10^{-5}
$$

to:

$$
10^{-6}.
$$

When a rejected fit already passes the branch-failure gate and $R^2$, but
misses one of the peak or complete-failure limits by only a small amount, the
fitter creates a near-pass continuation. The final acceptance rules are not
relaxed. The continuation only gives the same fitted parameter set more
optimizer evaluations.

The near-pass continuation can be created when:

$$
R^2>0
$$

and:

$$
B_a=1,
\qquad
U_b\le1.
$$

Each peak or failure error must also be within $0.03$ of its normal allowed
limit. For example, the peak-strain error normally must satisfy:

$$
e_{\varepsilon,\mathrm{peak}}
\le
0.10.
$$

The near-pass continuation can be created when:

$$
e_{\varepsilon,\mathrm{peak}}
\le
0.13.
$$

The accepted fit must still pass:

$$
e_{\varepsilon,\mathrm{peak}}
\le
0.10.
$$

The near-pass continuation allows:

$$
10\times
$$

more residual evaluations than the normal per-start limit and uses a
cost-improvement threshold of:

$$
10^{-6}.
$$

If that near-pass continuation still fails the final quality checks because it
used all allowed evaluations, and it still satisfies the near-pass conditions
above, the fitter creates one extended near-pass continuation. That extended
continuation allows:

$$
25\times
$$

more residual evaluations than the normal per-start limit. The final
acceptance rules are still unchanged.

---

### Stop Rule

The command-line value `--max-nfev` is the maximum number of residual
evaluations allowed for one fit.

Within one starting guess, the fitter watches the least-squares cost:

$$
C
=
\frac{1}{2}
\sum_i r_i^2.
$$

If the best cost fails to improve by at least:

$$
10^{-5}
$$

as a fraction of the previous best cost for $25$ optimizer callback calls in
a row, that starting guess is eligible for stagnation stopping. The fitter does
not allow that stop rule to act immediately. For one starting guess, define:

$$
n_{\mathrm{eval,max}}
=
\text{maximum residual evaluations allowed for that starting guess}.
$$

The stagnation stop is inactive until:

$$
n_{\mathrm{eval}}
\ge
\max
\left(
f_{\mathrm{eval}}\,n_{\mathrm{eval,max}},
5N_\theta
\right),
$$

where $n_{\mathrm{eval}}$ is the number of residual evaluations already used
by the current starting guess, and $N_\theta$ is the number of fitted
optimizer variables in the current fit. The default minimum-evaluation fraction
is:

$$
f_{\mathrm{eval}}
=
0.05.
$$

The command-line value `--min_eval` is given in percent. Therefore:

$$
\texttt{--min\_eval 5}
\Rightarrow
f_{\mathrm{eval}}
=
\frac{5}{100}
=
0.05.
$$

For one starting guess with:

$$
n_{\mathrm{eval,max}}
=
25000,
$$

and:

$$
N_\theta
=
147,
$$

the default minimum before stagnation stopping is:

$$
n_{\mathrm{eval,min}}
=
\max
\left(
0.05(25000),
5(147)
\right)
=
1250.
$$

Before this point, the fitter still records the best cost, but it resets the
consecutive stale-count used by the stagnation rule. Therefore an initially flat
or poor set of early optimizer steps cannot stop a start before the start has
used the requested minimum fraction of its evaluation budget.

After:

$$
n_{\mathrm{eval}}
\ge
f_{\mathrm{eval}}\,n_{\mathrm{eval,max}},
$$

the start stops only if the consecutive stale-count reaches its allowed value.
For normal starts that value is:

$$
25.
$$

For near-complete and near-pass continuations, $n_{\mathrm{eval,max}}$ is
larger, so the same $f_{\mathrm{eval}}$ rule is applied to the continuation's
larger evaluation budget.

Termination from SciPy's `ftol` cost-change rule is disabled, so the explicit
callback rule above, `--min_eval`, and `--max-nfev` control early stopping [4].

---



## Interpretation and Limitations

- A branch is an effective mechanical load path. Counts are neither literal
  filament counts nor independently measured molecular composition.
- Detection depends on sampling, noise, baseline processing, clipping, the
  0.05-strain exclusion, the spacing rule, and the chosen $L$.
- The 0.05 exclusion for both recruitment and break targets is retained from
  the current implementation. It is not inferred from the selected CSV.
- More parameters and good stress agreement do not establish identifiability.
  Branch permutations, correlated stiffness/viscosity, and different rupture
  parameters can describe similar aggregate curves.
- A fixed seed improves reproducibility of a search but does not quantify
  uncertainty. There are no confidence intervals, posterior sampling, or
  automatic validation against held-out experiments.
- Complete-failure acceptance is a modeling requirement. Near-complete
  acceptance instead means the spring has broken and at most one Maxwell
  branch remains; it is not a universal "96 percent" acceptance threshold.
- The quantity called stress_before_complete_failure is the maximum stress
  over steps before complete failure, not necessarily the immediately
  preceding sample. The effective near-complete residual uses the stress
  immediately before the latest break. These definitions are preserved.
- The active-stiffness residual sums intact, recruited spring moduli.
  Because of viscosity and rupture, this sum is not generally the derivative
  of total stress along the loading curve.
- The default fit uses pre-peak measurements. Its extrapolated failure
  behavior is a model prediction constrained by the acceptance rules.
- Simulated break events are resolved on the strain grid. Time-step changes
  can shift events; a convergence study is needed before interpreting
  small timing differences physically.
- The inherited simulator fields N0, f_star, and chi do not determine the
  fitted number of binary paths or introduce a surviving-population load
  division in the stress-based rupture equations used by this fitter.
- Source code, including diagnostic field definitions, remains authoritative
  where a historical name could suggest a different physical interpretation.

## Consolidation Changes

This repository is derived from the actin_start_noIntensity working version
of cell-celladhesion, including its then-uncommitted reader, plotting, and
GUI-startup repairs. It is not claimed to be an unchanged copy of the older
L_optimization_study branch.

1. Event detection, branch construction, fitting, and reporting are combined
   into fitter.py. The former study.py file and launcher handoff are absent.
2. A fitting run starts with an empty branch seed. The JSON loader accepts an
   internal build_default_branches=False option used by fitter.py.
   No temporary 1,000-branch model is created on either fitting startup path.
3. With a partial JSON seed that supplies global fracture values but no
   Maxwell branches, those values seed newly detected Maxwell paths. This is
   an explicit initialization choice; old generated branch defaults are not
   silently constructed to supply values. It changes starting guesses in
   that partial-config case, not the rupture law or the final fit constraints.
4. The source simulator's constitutive, activation, and rupture calculations
   are retained. Only JSON initialization was extended to avoid unwanted
   generated branches. Its optional standalone demonstration generator is
   retained for compatibility and is not used by the combined fitter.
5. Output locations no longer depend on Git or the current branch name.
   Results go under the selected directory. Source CSV files remain read-only.
6. The current actin/keratin allocation, event cutoffs, residuals, bounds,
   acceptance checks, retry rules, and fixed-seed behavior are retained.
7. NumPy, SciPy, and Matplotlib are the external calculation dependencies;
   Tkinter provides the desktop pickers. No Julia installation, intensity
   file, input/output repository folder, or external analysis script is needed.

Reproduction commands, tested dependency versions, file formats, and
operating instructions are isolated in [HowToRun.md](HowToRun.md).

## References

[1] Duque, J. et al. **Rupture strength of living cell monolayers.**
Nature Materials 23, 1563-1574 (2024).
https://doi.org/10.1038/s41563-024-02027-3.
Biological motivation and recruited-network rheology; not evidence for this
code's exact event detector or actin/keratin path counts.

[2] ComputationalMechanobiology. **IFTissueRheol.**
https://github.com/ComputationalMechanobiology/IFTissueRheol.
Historical recruited-Maxwell implementation reference. It is not a runtime
dependency or an assertion that the modified rupture model is identical.

[3] Bell, G. I. **Models for the specific adhesion of cells to cells.**
Science 200, 618-627 (1978). https://doi.org/10.1126/science.347575.
Exponential stress/force sensitivity motivates the local stress-based law.

[4] Virtanen, P. et al. **SciPy 1.0: fundamental algorithms for scientific
computing in Python.** Nature Methods 17, 261-272 (2020).
https://doi.org/10.1038/s41592-019-0686-2.

[5] Fornberg, B. **Generation of Finite Difference Formulas on Arbitrarily
Spaced Grids.** Mathematics of Computation 51, 699-706 (1988).
https://doi.org/10.1090/S0025-5718-1988-0935077-0.
General numerical-differentiation reference; the code's detector is its own
specified secant-slope calculation.

[6] Savitzky, A. and Golay, M. J. E. **Smoothing and Differentiation of Data
by Simplified Least Squares Procedures.** Analytical Chemistry 36,
1627-1639 (1964). https://doi.org/10.1021/ac60214a047.
General noise/differentiation reference. The code does not apply a
Savitzky-Golay filter to the input CSV.

[7] Kaplan, J. L., Bonfanti, A. and Kabla, A. J. **RHEOS.jl -- A Julia Package
for Rheology Data Analysis.** JOSS 4, 1700 (2019).
https://doi.org/10.21105/joss.01700.

[8] SciPy. **least_squares reference.**
https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html.

Implementation evidence: [fitter.py](fitter.py) and
[simulator.py](simulator.py). Experimental processing constants are inherited
from the supplied OlderCurveDataAnalysis.py functions identified above;
their local code provenance is distinct from independent calibration evidence.
