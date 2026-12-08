# Curve-Driven L Study

This branch retains the historical L-optimization-study mechanical model
and event-based branch construction, with faster numerical evaluation and
repaired input/output handling. Fluorescence intensity is not used.

Operating instructions and input formats: [how to use.md](<how to use.md>).

## Model and Units

The prescribed engineering strain is a positive constant-rate ramp,
$\varepsilon(t)=\dot\varepsilon t$. Stress and spring moduli are in kPa;
viscosities are in kPa s; rupture rates are in inverse seconds.
Recruitment strain is $\varepsilon_{c,j}$, stored as slack_strain.

All paths are in parallel and share the imposed strain:

~~~text
Common left boundary                         Common right boundary
   |--- spring K0; intact state b0 -------------------|
   |--- spring K1 -- dashpot eta1; intact state b1 ----|
   |--- slack epsilon_c,2 -- spring K2 -- eta2; b2 ----|
   |                         ...                     |
   |--- slack epsilon_c,M -- spring KM -- etaM; bM ---|
~~~

Each spring-dashpot pair is a Maxwell branch. The separate spring is not
part of a Maxwell branch. The first Maxwell branch has zero slack; the
remaining branches recruit at their assigned positive strains. Every
path is independently breakable. Actin/keratin labels in legends identify
the zero-slack/slack model paths, not measured molecular filament counts.

### Maxwell Equation

After recruitment, spring and dashpot extensions add, while their stresses
are equal:

$$
\varepsilon-\varepsilon_{c,j}=\varepsilon_{e,j}+\varepsilon_{v,j},
\qquad
\sigma_{M,j}=K_j\varepsilon_{e,j}=\eta_j\dot\varepsilon_{v,j}.
$$

Differentiating and eliminating the internal strains gives

$$
\dot\sigma_{M,j}+\frac{K_j}{\eta_j}\sigma_{M,j}
=K_j\dot\varepsilon,
\qquad \tau_j=\frac{\eta_j}{K_j}.
$$

For zero stress at recruitment and the imposed constant positive rate,

$$
\sigma_{M,j}(\varepsilon)=
\begin{cases}
0,&\varepsilon\le\varepsilon_{c,j},\\
\eta_j\dot\varepsilon
\left[1-\exp\left(-\frac{\varepsilon-\varepsilon_{c,j}}
{\dot\varepsilon\tau_j}\right)\right],
&\varepsilon>\varepsilon_{c,j}.
\end{cases}
$$

This closed form is evaluated over the entire strain grid with NumPy.
It replaces repeated stepping of the same linear equation; it is not a
new constitutive law. The optimized path is restricted to positive,
constant-rate monotonic loading, not unloading or cyclic loading.
Small exponential differences use expm1 to avoid cancellation [1].

### Path Rupture and Total Stress

For the separate spring, the unbroken path stress is $K_0\varepsilon$.
For each Maxwell path it is the expression above. Each path uses its own
stress-sensitive rupture rate,

$$
k_{\mathrm{off},j}
=k_{0,j}\exp\left(\frac{|\sigma_{\mathrm{path},j}|}{\sigma_{c,j}}\right).
$$

The exponential is numerically clipped at an exponent of 700, as in the
historical implementation. This is a stress-based phenomenological use of
Bell-type rate sensitivity [2], not a molecular-force calibration.

Define the cumulative hazard $H_j$, not an additional strain:

$$
H_j(t)=\int_{t_{\mathrm{recruit},j}}^t
k_{\mathrm{off},j}(s)\,ds.
$$

Since $\dot P_j=-k_{\mathrm{off},j}P_j$ and $P_j(0)=1$,

$$
P_j(t)=\exp[-H_j(t)].
$$

For example, $H_j=1$ means survival probability $e^{-1}\approx0.3679$.
It does not mean every path breaks when the hazard reaches one [3].

The simulator assigns each path a seeded unit-exponential threshold
$C_j=-\ln U_j$. The first random draw belongs to the spring; subsequent
draws belong to Maxwell branches in order. At each grid endpoint, the
code adds the endpoint rupture rate multiplied by the active part of
that time step. A path breaks irreversibly at the first endpoint for which
$H_j\ge C_j$. Its survival state $b_j$ becomes zero.

The resulting stress is

$$
\sigma=b_0K_0\varepsilon+\sum_{j=1}^{M}b_j\sigma_{M,j}.
$$

Rupture removes the broken path's contribution. There is no instantaneous
fixed-force redistribution to other paths: the experiment imposes strain.
The code also retains the counterfactual unbroken stress gamma for
compatibility; it is a stress output, not a strain variable.

## Curve-Driven Branch Construction

The source basis is L_optimization_study revision
35fdc0522484b194541f81386b7c0c65d2087741 from the original repository.
Its allocation is distinct from the later model that assigned extra
initially active branches from excess detected breaks.

For a candidate measured point $i$ and window size $L$,

$$
S_i^-=\frac{\sigma_i-\sigma_{i-L}}{\varepsilon_i-\varepsilon_{i-L}},
\qquad
S_i^+=\frac{\sigma_{i+L}-\sigma_i}{\varepsilon_{i+L}-\varepsilon_i},
\qquad
\Delta S_i=S_i^+-S_i^-.
$$

The default $L=4$ counts measured points on either side, not model
branches. Duplicate strains are excluded from this detector's working
curve; the retained measurement array used for fitting is not replaced
by that detector curve.

Positive local maxima of $\Delta S_i$ identify recruitment candidates.
Candidates are ranked by strength and separated by at least three median
positive measured strain spacings. Recruitment candidates below 0.05
strain are excluded. Break candidates combine negative slope-change
extrema with raw stress drops of at least 10% of the local mean absolute
stress. A slope-based break requires at least two negative slope changes
among its own position and the next two. Break targets below 0.05 are
excluded; duplicates are merged.

For $R$ accepted recruitment detections,

$$
N_{\mathrm{slack}}=\lceil1.5R\rceil,\qquad
N_{\mathrm{initially\ active}}=1,\qquad
N_{\mathrm{paths}}=2+\lceil1.5R\rceil.
$$

**The factor 1.5 is a historical allocation heuristic, not a derived
physical law or an additional set of measured events.** Extra recruitment
strains are inserted for the strongest detections, halfway between the
detected point and its left $L$-window endpoint, with a lower limit of 0.05.
They are recorded as model recruitments separately from detected events.
Break-target selection is capped at the available number of model paths,
as in the original L study. Break counts do not create additional
zero-slack Maxwell paths in this branch.

With no recruitment detections, the model has one separate spring and
one zero-slack Maxwell branch. No temporary 1,000-branch model is created.

~~~mermaid
flowchart TD
    A["Read stress, strain, time and experimental conditions"] --> B["Keep selected traces; apply the documented stress correction and first-peak clipping"]
    B --> C["Compute measured secant-slope changes using L points on each side"]
    C --> D["Select positive recruitment extrema at strain >= 0.05 and apply measured-spacing separation"]
    D --> E["Allocate ceil(1.5 x recruitment detections) slack Maxwell paths; retain one zero-slack Maxwell and one spring"]
    E --> F["Select measured rupture targets, capped at the allocated number of paths"]
    F --> G["Calculate starting values for every allocated path"]
    G --> H["Fit independent spring, Maxwell and rupture parameters against the full retained loading curve"]
    H --> I["Apply the unchanged peak, rupture and R-squared acceptance checks"]
    I --> J["Save accepted parameters and diagnostics; report rejection without inventing an accepted curve"]
~~~

## Initialization and Fitting

The branch list is fixed before optimization. The start labelled early SLS
sequential recruitment uses measured points nearest 2.5% and 5% strain to
estimate the spring and initially active Maxwell response. Subsequent
slack-branch guesses use the remaining measured stress after subtracting
the contributions of already initialized paths. Other historical starts,
adaptive starts and continuations remain available.

These estimates are starting guesses only. Each branch has independently
fitted $K_j,\eta_j,k_{0,j},\sigma_{c,j}$; the spring has independently fitted
$K_0,k_{0,0},\sigma_{c,0}$. Recruitment strains remain fixed. Stress fitting
therefore has $4M+3$ fitted parameters for $M$ Maxwell branches. Positive
parameters are optimized in logarithmic coordinates.

The objective is bounded least squares [4]:

$$
F=\frac12\left\|\mathbf r\right\|_2^2,\qquad
r_{\sigma,i}=
\left(0.25+0.75\frac{|\sigma_i^{\mathrm{exp}}|}{\sigma_{\max}}\right)
\frac{\sigma_i^{\mathrm{sim}}-\sigma_i^{\mathrm{exp}}}{\sigma_{\max}},
$$

where the ratio in the weight is clipped to [0,1] and
$\sigma_{\max}=\max_i|\sigma_i^{\mathrm{exp}}|$ with the existing numerical
floor. The complete residual vector concatenates this term with the
historical shape, event, timescale and failure terms. Their formulas are
implemented in residuals and its named helper functions in
[fitter.py](fitter.py); their multipliers are unchanged:

| Residual contribution | Multiplier |
| --- | ---: |
| Peak strain; peak stress | 500; 500 |
| Final stress | 150 |
| Complete-failure strain; pre-failure stress | 140; 100 |
| Event alignment | 6 |
| Branch-failure acceptance; completion | 80; 15 |
| Secant-slope shape; cumulative loading area | 1; 5 |
| Low/zero pre-peak stress; excessive pre-peak stress | 60; 60 |
| Pre-5% unbroken-response overshoot | 60 |
| Early-rupture stress-scale penalty | 100 |
| Local stress-drop alignment | 4 |
| L-window break alignment; break-drop excess | 3; 20 |
| Terminal unresolved-break forcing | 0: disabled |
| Lower/upper relaxation-time penalties | 30; 30 |
| Smooth slope-loss residual | 30 |
| Active total-stiffness penalty | 20 |

The pre-5% unbroken-response check includes the spring and the initially
active Maxwell branch. Early measurements remain in the full-curve
stress residual. The 5% strain event cutoff does not remove those
measurements from fitting and is not a prohibition of early simulated
rupture.

The existing parameter bounds and data-dependent stiffness, viscosity
and stress-scale bounds are retained. Default simulation strain step is
0.002 and seed is 1. The default budget is 300 solver evaluations per
initial starting guess, not per complete trace. Historical continuations
can increase this budget. Stagnation checks have a 5% budget floor plus a
parameter-count floor; that percentage is unrelated to 5% strain.

### Acceptance Is Not Proof of a Good Fit

The original checks retain $R^2>0$, peak strain and peak stress within
10%, and the existing rupture tests. Near-complete acceptance requires the
spring to be broken and at most one Maxwell branch unbroken. When literal
complete failure occurs, it must be no more than 10% before or 15% after
the measured peak strain, and the maximum preceding model stress must be
within 10% of the measured peak stress.

These are inherited criteria, not newly validated scientific thresholds.
A solver result can exhaust its evaluation budget yet pass these checks.
A curve can pass them while matching the loading shape poorly. Numerical
solver success, fit acceptance, curve agreement and literal rupture of
every path are separate reported properties. This branch does not hide
that limitation by tightening thresholds or relabelling rejected fits.

## Numerical and Software Changes

- Evaluate the exact constant-rate Maxwell response and cumulative-hazard
  crossing on whole arrays instead of nested time/branch stepping.
- Vectorize the same smooth slope-loss residual and reuse the sorted
  experimental curve within break-drop evaluation.
- Reuse one ordered derivative-worker pool across all starting guesses
  for a trace. Worker count is capped by the fitted parameter count.
  Worker numerical-library thread limits are temporary and restored.
- Correct initializer random-draw indexing: the spring consumes draw zero,
  so Maxwell initializers use the subsequent draws, matching the simulator.
- Retain the machine-precision step-size stopping guard introduced in the
  current application. It differs from the historical disabled step test.
  These initializer/stopping repairs can change optimizer trajectories;
  they are not presented as identical full-fit results.
- Reject nonfinite parameters and invalid grids before allocation; handle
  empty recruitment sets without arbitrary default branches.
- Preserve the saved fit's strain rate and rupture seed when running the
  standalone simulator, unless an explicit override is supplied.
- Retry atomic JSON replacement. Aggregate progress-write failures do
  not stop fitting; accepted model parameters are saved before CSV/plot
  export. An export failure is reported separately from model rejection.
- Keep the original single-axis fit-plot layout, GUI selections, optional
  video workbook, per-trace independence and error reports. No study.py,
  figures folder, raw-data folder or results folder is required.

### Verification and Measured Speed

Seventeen regression checks passed using Python 3.14, NumPy 2.4.6, SciPy
1.17.1 and Matplotlib 3.10.9. Checks cover all 13 supplied PVIgG traces'
event allocations, numerical comparison against the historical simulator,
random parameter sets, grid/recruitment boundaries, invalid inputs,
filtering on/off, cancellation, output failure, saved simulator defaults,
a short synthetic stress-optimization run and serial/parallel optimization.
Workbook checks used openpyxl from the bundled runtime.

In these checks, maximum absolute stress difference was
$2.97\times10^{-13}$ kPa and maximum residual difference was
$1.10\times10^{-11}$. Tested rupture grid steps matched exactly.
This is forward/residual verification, not a claim that every possible
parameter set or a complete new experimental fitting campaign was tested.

Median timings for one complete serial residual evaluation:

| Sample | Historical (ms) | Curve-driven (ms) | Speedup |
| ---: | ---: | ---: | ---: |
| 3 | 91.27 | 5.15 | 17.71 x |
| 4 | 80.85 | 4.04 | 20.01 x |
| 10 | 75.59 | 4.26 | 17.76 x |
| 13 | 56.86 | 3.89 | 14.62 x |

The median ratio across these four cases is 17.74 x. This is not an
end-to-end optimizer speedup: process startup, Jacobian construction,
solver linear algebra, retries and output still take time. Floating-point
differences and the documented initializer/stopping fixes can change
optimizer trajectories in this discontinuous rupture problem.

## Assumptions and Limits

The model is phenomenological. A Maxwell path is not a counted individual
filament, fluorescence intensity is not used as a modulus or path count,
and a detected slope change does not independently identify a molecular
rupture. The fixed gauge length used to convert displacement rate to
strain rate is 20 um unless explicitly supplied otherwise. A 60 um
displacement protocol is not a 60 um gauge length.

Experimental stress preprocessing follows the supplied analysis code.
Structured condition-column CSVs are already stress-corrected; legacy
Str0/Str1 traces use their documented divisors once. Originals are never
rewritten. See [how to use.md](<how to use.md>) for exact formats,
corrections, filters and outputs.

## References

1. NumPy, [expm1](https://numpy.org/doc/stable/reference/generated/numpy.expm1.html):
   stable evaluation of exponential differences.
2. Bell, G. I. (1978), *Models for the specific adhesion of cells to cells*,
   Science 200, 618-627. https://doi.org/10.1126/science.347575.
   Rate-law motivation, not evidence for this code's path counts.
3. NIST/SEMATECH, [Exponential distribution](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3667.htm):
   survival and inverse-survival identities.
4. SciPy, [least_squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html):
   bounded least-squares and ordered worker-map interface.
5. Duque et al. (2024), *Rupture strength of living cell monolayers*,
   Nature Materials 23, 1563-1574.
   https://doi.org/10.1038/s41563-024-02027-3.
   Biological/recruited-network context, not justification of the 1.5
   branch-expansion heuristic.

Implementation evidence: [fitter.py](fitter.py), [simulator.py](simulator.py),
and the historical revision identified above.
