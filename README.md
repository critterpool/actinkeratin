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

The mechanical calculation imposes a grip separation, computes the tensile
stress carried by each intact spring-Maxwell path, and removes a path from
the transmitted stress when its accumulated rupture rate reaches the
fixed random threshold assigned to that path. A measured upward slope change sets one delayed
recruitment strain; a measured downward event supplies a rupture-alignment
target. These measured features select the model structure and fitting
targets. They do not directly break simulated branches.

The recruitment strain of Maxwell branch $j$ is $\varepsilon_{c,j}$,
stored as slack_strain. The rupture stress scale $\sigma_{c,j}$ appears
in the rupture-rate equation. The simulator accumulates rupture rate
multiplied by recruited duration and compares that sum with a fixed random
threshold, calculated as $-\ln U_j$ by rupture_thresholds. These are the
calculations implemented by the code, not additional fitted material
properties. The rate, accumulated sum, and threshold are defined separately
in [Rupture and Load Sharing](#rupture-and-load-sharing).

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
   zero calculated reaction stress. There is no healing or gradual surviving-bond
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
11. The summed path stresses must be interpreted on one common specimen
    reference-area normalization. They are effective contributions to the
    measured total stress, not independently known stresses inside individual
    filaments of unknown cross-section. The code sums these contributions
    directly and contains no fitted filament-area fractions.
12. Engineering strain is used even for large extensions. The code does not
    implement finite-strain tensor kinematics, evolving specimen area, or a
    conversion between nominal and Cauchy stress. The linear spring and
    dashpot laws are therefore phenomenological branch laws; good agreement
    with a large-strain curve does not establish finite-strain material validity.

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
| $\varepsilon_{c,j}$ | Slack/recruitment strain, stored as slack_strain | dimensionless |
| $\varepsilon_{d,j}$ | Dashpot strain in branch $j$ | dimensionless |
| $\sigma_{M,j}$ | Constitutive Maxwell stress before rupture masking | kPa |
| $b_a,b_j$ | Spring/Maxwell intact states | 0 or 1 |
| $k_{0,a},k_{0,j}$ | Zero-stress rupture rates | $\mathrm{s}^{-1}$ |
| $\sigma_{c,a},\sigma_{c,j}$ | Rupture stress scales | kPa |
| $\tau_j=\eta_j/K_j$ | Maxwell relaxation time | s |
| $H_j$ | Cumulative hazard: time integral of rupture rate, accumulated only after recruitment | dimensionless |
| $C_j=-\ln U_j$ | Fixed random break threshold; $U_j$ is drawn once per path from the uniform distribution | dimensionless |
| $\mathcal A,\mathcal K$ | Index sets of zero-slack actin-associated and positive-slack keratin-associated Maxwell paths | index sets |

The subscript $a$ identifies the separate elastic spring; $j$ identifies any
Maxwell path. Superscripts $n,n+1$ identify consecutive simulation steps;
$-,+$ identify immediately before and after the removal of a ruptured path
at the same imposed strain. The code name elastic.K0 denotes $K_a$; a
subscript 0 in a historical code field must not be interpreted as proof that
only one initially active Maxwell branch exists.

The term "stiffness" here denotes a stress-strain modulus, not a force per
displacement. A 30 kPa bound on $K_j$ is not a 30 kPa cap on branch stress.

### Maxwell Element

A spring and a dashpot in series carry the same stress. Their strains add.

~~~mermaid
flowchart LR
    L["Left end of path"] --- S["Spring modulus K_j<br/>σ_M,j = K_j ε_e,j"]
    S --- D["Dashpot viscosity η_j<br/>σ_M,j = η_j dε_d,j/dt"]
    D --- R["Right end of path<br/>ε - ε_c,j = ε_e,j + ε_d,j"]
~~~

**Figure 1. Series equilibrium and strain compatibility.** $K_j$ relates
elastic spring strain to stress; $\eta_j$ relates dashpot strain rate to the
same stress. The slack $\varepsilon_{c,j}$ is first subtracted from the imposed branch
strain. The remaining strain is divided between the spring and dashpot,
not applied independently in full to both elements. This is the classical
Maxwell topology [7], implemented in simulator.advance_branch_states.

### Standard Linear Solid and Generalized Maxwell Model

A spring in parallel with one zero-slack Maxwell branch is a standard linear
solid when rupture is disabled. Additional zero-slack Maxwell branches form a
generalized Maxwell response. These are limiting cases of the full model [7].
In this limiting calculation, disabling rupture means setting the separate
spring's $k_{0,a}$ and every Maxwell path's $k_{0,j}$ to zero. Holding
positive rupture parameters fixed during fitting does not disable rupture.

~~~mermaid
flowchart LR
    L["Fixed rigid grip"] --- A["Separate spring<br/>σ_a = K_a ε"]
    A --- R["Moving rigid grip<br/>u = ℓ_0 ε"]
    L --- S["Maxwell spring<br/>σ_M,1 = K_1 ε_e,1"]
    S --- D["Series dashpot<br/>σ_M,1 = η_1 dε_d,1/dt"]
    D --- R
~~~

**Figure 2. Parallel compatibility.** Both complete paths experience the
same grip-to-grip strain. The Maxwell spring and dashpot divide that path's
strain internally. Their stresses are not equal to the stress in the separate
spring; the two path stresses add. This figure shows the intact, zero-slack
limiting case, not the full rupturing network. Its relaxation modulus is
derived below and agrees with standard linear viscoelasticity [7].

A Kelvin-Voigt element would place a spring and dashpot directly in parallel.
That is **not** the topology of an individual Maxwell branch in this code.

### Full Recruited, Breakable Model

~~~mermaid
flowchart LR
    L["Common fixed grip"] --- A["Separate elastic path<br/>Spring modulus K_a"]
    A ---|"Transmitted stress b_a K_a ε"| R["Common moving grip<br/>ε = imposed rate × time"]
    L --- AS["Each actin-associated spring<br/>K_j; zero slack ε_c,j = 0"]
    AS --- AD["Series dashpot η_j<br/>Active from strain zero"]
    AD ---|"Transmitted stress b_j σ_M,j"| R
    L --- KS["Each keratin-associated spring<br/>K_j; positive slack ε_c,j"]
    KS --- KD["Series dashpot η_j<br/>Tension only if ε - ε_d,j > ε_c,j"]
    KD ---|"Transmitted stress b_j σ_M,j"| R
~~~

**Figure 3. Constructed model and stress contributions.** Each colored row
represents a set of independently parameterized Maxwell paths, not one shared
spring or dashpot for the entire molecular family. Each intact path carries
its own stress under the common imposed strain. A keratin-associated path
begins carrying tension only after its slack is taken up. The slack is a
kinematic condition, not an additional series spring. The factors $b_a,b_j$
remove ruptured paths from the sum; they are not fractional damage inside
an intact spring. The actin/keratin assignments and event-count rule are
project assumptions motivated by recruited-network behavior [1], not a
molecular identification established by the schematic.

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
\varepsilon-\varepsilon_{c,j}=\varepsilon_{e,j}+\varepsilon_{d,j}
=\frac{\sigma_{M,j}}{K_j}+\varepsilon_{d,j}.
$$

Differentiating with fixed $K_j$ and $\varepsilon_{c,j}$ gives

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
0,&\varepsilon\le \varepsilon_{c,j},\\
\eta_j\dot{\varepsilon}
\left[1-\exp\left(-\dfrac{\varepsilon-\varepsilon_{c,j}}
{\dot{\varepsilon}\tau_j}\right)\right],&\varepsilon>\varepsilon_{c,j}.
\end{cases}
$$

Immediately after recruitment the response is approximately
$K_j(\varepsilon-\varepsilon_{c,j})$. At long active times it approaches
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

Subtracting dashpot strain from total branch strain gives
$\varepsilon-\varepsilon_{d,j}$. Of that remainder, $\varepsilon_{c,j}$ takes up slack;
only $\varepsilon-\varepsilon_{d,j}-\varepsilon_{c,j}$ stretches the Maxwell spring.
A positive-slack branch carries tensile stress when

$$
\varepsilon-\varepsilon_{d,j}>\varepsilon_{c,j}.
$$

Zero-slack branches are treated as active from the start. At zero imposed
strain, their initial stress remains zero: activity does not imply prestress.
For an initially slack path under the implemented monotonic loading, both
stress and dashpot strain remain zero until recruitment, so its first
recruitment occurs at $\varepsilon=\varepsilon_{c,j}$. The strict inequality determines
the first positive tensile extension; reaching equality does not create a
finite stress jump.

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
\frac{\varepsilon_{n+1}-\varepsilon_{d,j}^{n}-\varepsilon_{c,j}}
{\dot{\varepsilon}},0,\Delta t_n\right),
\qquad
\Delta t_i=\Delta t_n-\Delta t_a.
$$

The Maxwell update uses $\Delta t_a$, not the entire step. The first recorded
recruitment strain is
$\varepsilon_{n+1}-\dot{\varepsilon}\Delta t_a$.
This avoids applying a full step of loading or accumulating rupture rate before a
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

### Constant-Rate Numerical Evaluation

The fitter calls simulate_mean_field. For the implemented positive,
constant-rate history with zero initial branch stress, this function now
evaluates the constant-rate Maxwell solution derived above directly on
the existing strain grid. It does not integrate a different constitutive
equation or change the grid spacing. The optional discrete simulation still
uses advance_branch_states.

The recruited duration for a step is evaluated as

$$
\Delta t_{a,j,n}
=\frac{\max\!\left(0,\,
\varepsilon_{n+1}-\max(\varepsilon_n,\varepsilon_{c,j})
\right)}{\dot\varepsilon}.
$$

This expression follows from the overlap between the step and the
post-recruitment loading interval. The rupture calculation retains the
end-of-step branch stress, the same active duration, and the same seeded
threshold for each path. Array evaluation replaces repeated Python steps;
it does not replace the stepwise rupture sum with a continuous-time
rupture calculation.

The implementation uses -expm1(-x) to evaluate $1-\exp(-x)$ accurately
when $x$ is small [9]. The stress update is written as

$$
\sigma_{M,j}^{n+1}
=\sigma_{M,j}^{n}e^{-\Delta t_a/\tau_j}
+\eta_j\dot\varepsilon
\left[-\operatorname{expm1}(-\Delta t_a/\tau_j)\right].
$$

This is an algebraic rearrangement, not a change of modulus, viscosity,
or relaxation time. It avoids cancellation between nearly equal
floating-point values. The same stable factor is used in initial guesses
and in the discrete simulator's Maxwell updates.

Only the first threshold crossing determines path rupture. During array
evaluation, an individual nonnegative rupture-rate increment is limited
to that path's fixed threshold before summation, solely to avoid numerical
overflow. If the increment is smaller, it is unchanged; if it is at least
the threshold, both calculations rupture the path at that step. Subsequent
steps remain broken. This numerical operation does not cap constitutive
stress or change the exponential rupture-rate equation.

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

### Cumulative Hazard and Binary Rupture

The **cumulative hazard** $H_j(t)$ is the dimensionless time integral of the
assumed rupture rate [10]. It is not mechanical energy, stress, strain,
elapsed time alone, or a measured damage fraction. Epsilon notation is
reserved for strain throughout this document.

$$
H_j(t)=\int_{t_{\mathrm{rec},j}}^t k_{\mathrm{off},j}(s)\,ds.
$$

Its dimensions are $[H_j]=\mathrm{s}^{-1}\mathrm{s}=1$.
The following derivation begins with the stochastic rupture assumption
used by the code, not with an additional Maxwell constitutive equation.
For an intact branch over a sufficiently small interval,

$$
\Pr\!\left(
\text{rupture in }[t,t+\Delta t)
\mid \text{intact at }t
\right)
=k_{\mathrm{off},j}(t)\Delta t+o(\Delta t).
$$

Define $S_j(t)$ as the probability that the branch remains intact after
recruitment. Multiplication by its conditional probability of surviving
the next interval gives

$$
S_j(t+\Delta t)
=S_j(t)\left[1-k_{\mathrm{off},j}(t)\Delta t+o(\Delta t)\right].
$$

Subtracting $S_j(t)$, dividing by $\Delta t$, and taking the limit gives

$$
\frac{dS_j}{dt}=-k_{\mathrm{off},j}(t)S_j(t),
\qquad S_j(t_{\mathrm{rec},j})=1.
$$

Separation of variables then gives

$$
\ln S_j(t)
=-\int_{t_{\mathrm{rec},j}}^t k_{\mathrm{off},j}(s)\,ds,
\qquad
\boxed{S_j(t)=e^{-H_j(t)},\quad H_j(t)=-\ln S_j(t).}
$$

These are the standard survival-function and cumulative-hazard
identities [10]. Applying the rupture rate to irreversible loss of an
entire effective mechanical branch is the model assumption. The Maxwell
stress equation alone does not establish that assumption or derive a
fracture-energy criterion.

**Interpretation example.** If $H_j=1$, then

$$
S_j=e^{-1}\simeq0.367879,\qquad
\Pr(\text{ruptured by }t)=1-e^{-1}\simeq0.632121.
$$

Thus the survival probability is about 36.8%, and the rupture probability
is about 63.2%. This does not mean that every branch breaks at $H_j=1$.
$H_j$ can exceed one and is not itself a fraction of broken branches.

The simulator instead assigns each branch a fixed random threshold using
the inverse survival function of the standard exponential distribution [11]:

$$
U_j\sim\operatorname{Uniform}(0,1),\qquad
C_j=-\ln U_j,\qquad
b_j=\mathbf{1}_{H_j<C_j}.
$$

The sampling rule follows directly:

$$
\Pr(C_j>H_j)
=\Pr(-\ln U_j>H_j)
=\Pr(U_j<e^{-H_j})
=e^{-H_j}=S_j.
$$

Consequently the first threshold crossing reproduces the assumed
survival law. The sampled threshold is dimensionless, not a critical
stress. It is distinct from the stress scale $\sigma_{c,j}$ inside the
rupture-rate equation.

The default simulation draws one $C_j$ for each Maxwell path and one $C_a$
for the separate spring, once per simulation with seed 1. They are generally
different between paths and are held unchanged during that simulation.
Reusing the seed and branch order reuses the same draws across parameter
evaluations. It does not assign a common critical stress to the network.
Each step
uses the end-of-step rate:

$$
H_j^{n+1}=H_j^n+
k_{\mathrm{off},j}(\sigma_{M,j}^{n+1})\,\Delta t_a.
$$

The spring uses the full $\Delta t_n$. Rupture is recorded at the step-end
strain when the accumulated rate first crosses the threshold. Subsequent
transmitted stress is zero. The array calculation can continue accumulating
numerical increments after that step, but cannot restore the broken state.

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
flowchart TD
    S["Initially slack path: b_j = 1<br/>ε - ε_d,j ≤ ε_c,j<br/>Stress = 0; integrated rupture rate H_j = 0"]
    S -->|"ε - ε_d,j > ε_c,j"| T["Recruited intact path: b_j = 1<br/>Maxwell stress evolves with K_j and η_j<br/>H_j increases by k_off,j × recruited duration"]
    T -->|"H_j ≥ C_j; C_j = -ln U_j, drawn once per path"| B["Irreversible rupture: b_j becomes 0<br/>Transmitted branch stress b_j σ_M,j = 0<br/>All subsequent contributions remain zero"]
~~~

**Figure 4. Recruitment is a strain-compatibility condition; rupture is an
accumulated-rate condition.** During an initially slack interval,
$\Delta t_{a,j}=0$, so no rupture rate is accumulated. After recruitment,
the spring stores elastic strain and the dashpot evolves according to
$\dot\varepsilon_{d,j}=\sigma_{M,j}/\eta_j$. The end-of-step path stress sets
the Bell-type rupture rate. When $H_j^{n+1}\ge C_j$, the intact state changes
irreversibly from 1 to 0 and the branch contributes no transmitted stress
at that step or any later step. An increased stress raises the rate; it does
not by itself satisfy an instantaneous critical-stress failure test.

For example, at a constant path stress $\sigma_*$ after recruitment, the
continuous-time law would give

$$
H_j(t)=k_{0,j}e^{|\sigma_*|/\sigma_{c,j}}(t-t_{\mathrm{rec},j}),
\qquad
t_{b,j}-t_{\mathrm{rec},j}
=\frac{C_j}{k_{0,j}e^{|\sigma_*|/\sigma_{c,j}}}.
$$

This analytical constant-stress limit checks the implemented rate accumulation; it is
not an additional loading mode implemented by the constant-strain-rate
simulator. The default simulator records rupture at a step endpoint rather
than interpolating this continuous-time crossing within the step.

Initially active paths enter the loaded state at zero strain. The spring has
no slack stage.
After rupture, the code still advances an unmasked constitutive state solely
to calculate the reported counterfactual $\Gamma$. That diagnostic state does
not restore a physical connection or carry stress in the fitted response.

### What Is Shared After a Break

Parallel paths share **strain**, not equal force. Immediately removing one
path reduces the total required stress under the prescribed displacement.
There is no operation that divides its released load among the surviving
paths. Their constitutive stresses continue to follow their own strain
history and relaxation equations. Force-controlled redistribution would
require a different boundary-condition calculation.

~~~mermaid
flowchart LR
    P["Immediately before removal<br/>Path j intact: b_j = 1<br/>Total stress σ⁻ includes σ_M,j⁻"]
    P -->|"Path j ruptures at the same imposed strain"| N["Immediately after removal<br/>Path j broken: b_j = 0<br/>Total stress σ⁺ = σ⁻ - σ_M,j⁻"]
    N --> C["Other intact paths<br/>Keep the same instantaneous strain<br/>No redistributed stress is added"]
~~~

**Figure 5. Stress loss at fixed instantaneous strain.** For removal of a
single Maxwell path $j$, with no simultaneous additional break,

$$
\varepsilon^+=\varepsilon^-,\qquad
\sigma_{M,r}^{+}=\sigma_{M,r}^{-}\quad(r\ne j),\qquad
\sigma^+=\sigma^- -\sigma_{M,j}^{-}.
$$

The superscripts compare removal at the same strain, not consecutive
loading steps: the remaining paths can subsequently gain or relax stress
as loading continues. Simultaneous breaks subtract the sum of their path
stresses, and rupture of the separate spring subtracts $K_a\varepsilon$.
The simulator does not solve a force-controlled re-equilibration problem.
Its finite recorded step also contains the strain increment before rupture,
so the difference between two sampled total stresses need not equal only
the negative stress of the removed path.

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
- run.json and selection_audit.csv record settings, exclusions, source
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
For supplied zero-slack Maxwell seeds, sum their moduli and viscosities and
divide each total by the newly constructed actin-associated count. Copy the
first supplied zero-slack branch's two rupture parameters to every initially
active branch. For supplied positive-slack seeds, use the separate medians
of their moduli, viscosities, zero-stress rupture rates, and rupture stress
scales for each newly constructed keratin-associated branch. Recruitment
strains still come from measured events, not the seed's former slack list.
These rules are implemented in params_with_recruitment_strains; subsequent
starting-guess calculations and the stated parameter bounds can alter these
initial numerical values before least-squares iteration begins.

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
Detected $\varepsilon_{c,j}$ values are not optimized. Positive stiffness, viscosity, rate,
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
has a global upper bound of $10^4$ kPa. The adjacent-slope cap is floored at
$10^{-8}$ kPa and is omitted if no finite positive slopes exist. These are per-parameter bounds, not
a physical identification of a filament modulus or total tangent stiffness.

| Fitted parameter | Global interval before trace-specific restrictions |
| --- | --- |
| $K_a$ | $10^{-8}$ to $10^4$ kPa |
| $K_j$ | $10^{-8}$ to 30 kPa |
| $\eta_j$ | $10^{-3}$ to $10^8$ kPa s |
| $k_0$ for each fitted path | $10^{-15}$ to $10^2$ $\mathrm{s}^{-1}$ |
| $\sigma_c$ for spring/initially active paths | $10^{-4}$ to $10^2$ kPa |
| $\sigma_c$ for slack paths | Lower bound raised to $10^{-3}$ kPa |

For a finite positive experimental peak stress, a rupture stress-scale
upper bound is the smaller of 100 kPa and the larger of that peak stress
and the applicable stress-scale lower bound. Without a positive peak stress,
this experimental-peak restriction is omitted. At the end of bound assembly,
fit_bounds replaces a lower bound by the upper bound if the former would
otherwise exceed the latter. These exact search-space restrictions are
numerical hypotheses, not physical limits established by the cited papers.

Define the branch-active time scale

$$
T_j=\max\left(
\frac{\varepsilon_{\mathrm{peak}}-\varepsilon_{c,j}}{|\dot{\varepsilon}|},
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
    D["Measured curve: L-offset slope changes and raw stress drops<br/>Recruitments = positive local maxima<br/>Rupture targets = retained negative minima or drops"]
    D --> N["Construct one separate spring<br/>Keratin count = recruitment count<br/>Actin count = max of 1 and breaks minus recruitments minus 1"]
    N --> P["Fit each path independently<br/>Vary modulus, viscosity and rupture-rate parameters<br/>Keep counts and recruitment strains fixed"]
    P --> Q["After the search, require<br/>Peak stress and strain errors ≤ 10% each<br/>Spring broken; intact Maxwell count ≤ 1; finite R² > 0"]
    Q --> F["If all paths broke, also require<br/>Failure strain = 90-115% of measured peak strain<br/>Maximum earlier stress within 10% of measured peak stress"]
~~~

**Figure 6. Measured features determine the network structure; optimization
determines its material and rupture parameters.** The count equations are
$N_{\mathcal K}=N_{\mathrm{up}}$ and
$N_{\mathcal A}=\max(1,N_{\mathrm{down}}-N_{\mathrm{up}}-1)$, with one
additional spring. The complete-failure limits are a strain between 90% and
115% of measured peak strain and a maximum pre-failure stress within 10% of
measured peak stress. The full acceptance conditions and retry limits are
derived below. A least-squares stopping condition is not, by itself, physical
acceptance of the calculated curve.

The files selected through the GUI need not be inside this repository.
Outputs are written beneath the selected output directory, organized by
experiment, sample, and tested $L$. There is no Git-branch output prefix.
Detailed paths and failure files are specified in HowToRun.md.

### One Objective Evaluation

~~~mermaid
flowchart TD
    T["Advance the common imposed strain<br/>Elapsed time Δt = Δε / imposed rate<br/>Calculate each path's recruited portion Δt_a,j"]
    T --> M["Integrate each active Maxwell path<br/>dσ_M,j/dt + K_j σ_M,j / η_j = K_j dε/dt<br/>Separate spring stress = K_a ε"]
    M --> H["Accumulate rupture rate during each recruited interval<br/>H_j ← H_j + k_0,j exp(|σ_M,j| / σ_c,j) Δt_a,j<br/>The separate spring uses its own parameters and full Δt"]
    H --> R["Remove path j when H_j ≥ C_j<br/>Keep each broken-path indicator at zero<br/>Sum only intact-path stresses"]
    R --> C["Interpolate total stress to measured strains<br/>Evaluate each defined weighted discrepancy r_i<br/>Least-squares cost = one-half the sum of r_i squared"]
~~~

**Figure 7. Mechanical calculation within one trial parameter evaluation.**
The strain increment is $\Delta\varepsilon$ and its duration is
$\Delta t=\Delta\varepsilon/\dot\varepsilon$. Recruitment, stress evolution,
and rupture removal use the equations in Figures 3-4; the optimizer does
not substitute a different mechanical model for different starting guesses.
Every trial returns the same number of discrepancy terms for the same
experimental curve and event lists.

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

where each $r_i$ is one weighted, nondimensional discrepancy or penalty.
The optimizer seeks to reduce this sum; it does not guarantee its global
minimum. A computed curve is saved as an accepted stress fit only after the
separate quantitative checks below pass. A penalty is not an additional
force, stress contribution, or constitutive law.

Unless a term defines a different scale explicitly, the pointwise stress
scale is $\max_m|\sigma_{\mathrm{exp},m}|$, floored at $10^{-12}$ kPa,
and the peak-strain scale is
$\max(|\varepsilon_{\mathrm{peak,exp}}|,\Delta\varepsilon,10^{-12})$.
Numerical denominator floors prevent division by zero; they are not
experimentally established stress or strain resolution limits.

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
intact, recruited spring moduli above 1.5 times the 95th percentile of
positive measured L-offset loading slopes. This is a fitting residual only; it does not change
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

This term adds cost whenever the simulated total stress exceeds the measured
peak stress before 90% of measured peak strain. It can discourage such an
overshoot; it does not make it mathematically impossible. No elastic-energy
balance or fracture-energy criterion is calculated by this penalty.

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
=\max\left(\frac{t_{\max}-t_{\min}}{N_t-1},10^{-12}~\mathrm{s}\right).
$$

Here $N_t$ is the number of finite retained time measurements. If there are
fewer than two values or their span is nonpositive, use
$\max(\Delta\varepsilon/\max(|\dot\varepsilon|,10^{-12}~\mathrm{s}^{-1}),10^{-12}~\mathrm{s})$.
This is a mean time interval inferred from the retained time span, not the
smallest observed interval despite the historical subscript min.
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
0, & \varepsilon_{c,j}=0,\\
\varepsilon_{c,j}, & \varepsilon_{c,j}>0.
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

The fitter compares stress-strain derivatives estimated on the sorted,
unique measured strain grid. Both measured and interpolated simulated
stresses are differentiated with numpy.gradient, then their derivatives
are averaged with a uniform odd window
$w=\max(3,\min(9,2\lfloor N/25\rfloor+1))$, reduced to the available array
length if needed. Endpoints are padded by repeating their edge values.
Let the resulting averaged derivatives be denoted by the derivatives below:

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

This term penalizes differences between those averaged derivatives. The
90th-percentile derivative scale is floored at $10^{-12}$ kPa. The moving
average is used only for derivative-based calculations; the stress fitting
target remains the unsmoothed retained measurements.

#### Branch-Break And Recruitment Targets

Two different measured-feature calculations are present. The branch-count
calculation uses the unsmoothed $L$-offset secants defined in Detection and
Branch Construction. An auxiliary residual calculation uses gradients and
averaged gradients. Its thresholds and purpose are stated here so the two
must not be read as one interchangeable detector.

For the auxiliary calculation, let $S_m$ denote the moving-average-filtered
gradient, with the window and endpoint convention defined in Slope Residual:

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

For negative changes, a downward auxiliary target is retained when
$-\Delta S_m\ge\max(P_{75}(-\Delta S\mid\Delta S<0),0.05K_g)$.
For positive changes, use
$\Delta S_m\ge\max(P_{75}(\Delta S\mid\Delta S>0),0.05K_g)$.
Here $P_{75}$ is the 75th percentile of the specified positive magnitudes
and $K_g=\max(P_{90}(|S|),10^{-12}~\mathrm{kPa})$.
An empty positive or negative set contributes no targets of that sign.
The downward auxiliary target is placed at the adjacent strain midpoint:

$$
\varepsilon_{\mathrm{break},j}
=\frac{\varepsilon_m+\varepsilon_{m+1}}{2}.
$$

A positive auxiliary target is placed at the same midpoint:

$$
\varepsilon_{\mathrm{recruit},j}
=\frac{\varepsilon_m+\varepsilon_{m+1}}{2}.
$$

Auxiliary targets closer than
$\max(5\Delta\varepsilon,0.02\max(\varepsilon_{\max}-\varepsilon_{\min},\Delta\varepsilon))$
are merged by replacing the preceding target by the mean of that target and
the incoming one. At least eight unique measured strain points are required
for this auxiliary calculation. It does not determine the branch counts.

If a nonempty merged $L$-based break list is supplied, the auxiliary nearest
rupture/recruitment timing residuals are not added. If that list is empty,
they use weight 6 and the nearest simulated Maxwell rupture or recruitment,
respectively. The auxiliary stress-drop comparison remains present when
auxiliary downward targets exist, with weight 4. These are fitting
discrepancies, not instructions to break a branch directly.

The primary, merged $L$-based rupture-target list comes from the following
two unsmoothed calculations and is the list used for branch allocation.

The first detector uses the slope change computed from points $i-L$, $i$,
and $i+L$:

$$
\Delta S_i=S_i^+-S_i^-.
$$

A downward index $i$ enters the break-target list when at least two of the
next three checked slope changes are negative **and** its slope change is
a negative local minimum:

$$
\Delta S_i<0,\qquad \Delta S_i\le\Delta S_{i-1},\qquad
\Delta S_i<\Delta S_{i+1}.
$$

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

~~~mermaid
flowchart LR
    A["Measured index k-L<br/>Strain ε_k-L; stress σ_k-L"]
    B["Measured index k<br/>Strain ε_k; stress σ_k"]
    C["Measured index k+L<br/>Strain ε_k+L; stress σ_k+L"]
    A -->|"Left secant S_k⁻ = stress increase / strain increase"| B
    B -->|"Right secant S_k⁺ = stress increase / strain increase"| C
    B --> D["Secant stiffness change<br/>ΔS_k = S_k⁺ - S_k⁻<br/>Not a second derivative"]
~~~

**Figure 8. Secant-slope construction.** The left and right slopes have
units of kPa because engineering strain is dimensionless. Their difference
measures a change in secant stiffness; it is not divided by a strain interval
and therefore is not a second derivative. The drawing illustrates geometry
only and contains no experimental or fitted data.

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

The three-center neighborhood is symmetric about $i$. It differs from the
forward offsets $i,i+1,i+2$ used to retain a downward event in the rupture
target detector. The symmetric neighborhood below is used only to choose
where the smooth slope-loss residual is evaluated.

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
30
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

~~~mermaid
flowchart TD
    C{"At centers i-1, i, i+1:<br/>At least two measured ΔS values negative;<br/>their mean strictly negative;<br/>center farther than three median positive strain spacings from every rupture target?"}
    C -->|"All three conditions satisfied"| Y["Append the smooth slope-loss residual<br/>30 × simulated-minus-measured mean ΔS<br/>divided by the defined stiffness scale"]
    C -->|"Any condition not satisfied"| N["Append no smooth slope-loss term at this center<br/>Keep other residuals and mechanical equations unchanged"]
~~~

**Figure 9. Exact selection of smooth slope-loss residuals.** The stiffness
scale is $\max(\sigma_{\mathrm{scale}}/\varepsilon_{\mathrm{scale}},10^{-12}~\mathrm{kPa})$.
If there are no detected rupture targets, the distance test excludes no
centers. If the measured spacing scale cannot be computed, the code excludes
only centers within an absolute strain tolerance of $10^{-12}$ of a target.
The coefficient is **30**, the value of SMOOTH_RELAXATION_WEIGHT in the
current fitter, not 10. This documentation correction changes no residual
calculation. A decrease in measured secant slope is not by itself evidence
that a particular filament relaxed or ruptured.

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

For the near-complete case just defined, the corresponding stress is the
last sampled simulated stress strictly before that latest break:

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

For **literal complete failure**, the implemented stress definition is
different:

$$
\sigma_{\mathrm{fail,fit}}
=\max_{\varepsilon_n<\varepsilon_{\mathrm{failure,sim}}}\sigma_n.
$$

It is the maximum over all preceding simulated samples, not necessarily
the value immediately before the final path ruptures. The code function
stress_before_complete_failure uses this maximum. The distinction matters
when an earlier stress peak precedes final rupture. It is retained here as
a documented implementation behavior, not silently replaced by a different
failure criterion.

If literal complete failure is not reached and either $B_a\ne1$ or $U_b>1$,
there is no effective break point. In that case the fitter keeps the hard
missing-failure stress penalty:

$$
r_{\sigma_{\mathrm{before\ failure}}}=100.
$$

This adds a fixed residual of 100 when too many paths remain intact; it is
not a pressure or force applied to the material. In the same missing-failure
case, the failure-strain residual uses the last simulated strain instead of
an event strain. The simulation extends to
$\varepsilon_{\max}+\max(0.15\varepsilon_{\max},5\Delta\varepsilon)$,
where $\varepsilon_{\max}$ is the largest retained measured strain, floored
at $\Delta\varepsilon$ for this calculation.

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

When literal complete failure exists, the accepted **maximum pre-failure
stress** window is:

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

The diagnostic fields written inside `fit.json` and to failed-fit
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

If complete failure is reached, the maximum stress over sampled strains
strictly before complete failure must also satisfy:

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

Here $\sigma_{\mathrm{peak,exp}}$ is the experimental peak stress. For every
initially active Maxwell branch, the initialization floor is:

$$
\sigma_{c,0,\min}
=
\left|
\sigma_{\mathrm{exp}}(0.05)
\right|.
$$

The subscript 0 above is historical notation for any path in $\mathcal A$,
not an assumption that there is exactly one. For recruited Maxwell branches:

$$
\sigma_{c,j,\min}
=
10^{-3},
\qquad
j\in\mathcal K.
$$

The simulator advances the rupture counter for branch $j$ using:

$$
H_j
\leftarrow
H_j
+
k_{\mathrm{off},j}\Delta t_{a,j},
$$

where $H_j$ is the same time-integrated rupture rate used in the mechanical
derivation, and $\Delta t_{a,j}$ is only the recruited portion of the step.
The rupture rate of Maxwell branch $j$ is:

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
H_j
\ge
C_j,
$$

where $C_j=-\ln U_j$ is the same fixed random threshold used by the simulator, not a
critical stress. The starting-guess routine approximates the integrated
stress-dependent factor from recruitment to the assigned trial break strain:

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
C_j
}{
I_j
}.
$$

This calculation estimates a rate that would reach the initializer's assigned
random threshold at its trial break strain, subject to bound clipping and
integration error. It changes only the starting parameter vector, not the
rupture law or measured stress.

**Initialization draw alignment, corrected during debugging.**
apply_branch_specific_rupture_start and simulate_mean_field now both draw
$M+1$ fixed random thresholds. Array element 0 belongs to the separate
spring; element $j+1$ belongs to zero-based Maxwell branch $j$.
The initializer uses rupture_thresholds(1 + M)[1:] to match that ordering.
Previously, it drew only $M$ thresholds and incorrectly assigned element
$j$ to Maxwell branch $j$. This correction changes rupture-parameter
starting estimates, not the simulator's random draws, rupture equation,
recruitment strains, measured data, or acceptance conditions. Trial rupture
times remain approximate because the initializer uses an approximate
integration and its parameters are clipped to bounds.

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

the next starting guess uses, before bound clipping,
$k_0^{\mathrm{start}}=\max(50k_0,0.25/t_p)$ and
$\sigma_c^{\mathrm{start}}=\min(0.5\sigma_c,
\max(\sigma_{\mathrm{peak,exp}}/6,10^{-4}~\mathrm{kPa}))$,
where $t_p$ is the loading time to the measured peak, floored at $10^{-8}$ s.
These changes increase rupture rates at a given tensile stress; they do not
guarantee a rupture event or alter the measured curve.

Let $q_B=(B_a+B_b)/B_{\mathrm{total}}$. The nonnegative lateness measure is
$s_{\mathrm{late}}=\operatorname{clip}(e_f,0,1)$ if the signed relative
complete-failure strain error $e_f$ is finite; otherwise it is
$\operatorname{clip}(\max(s_B,1-q_B),0,1)$.
If some branches break but the spring/remaining-Maxwell acceptance condition
fails, the first rupture-rate adjustment uses:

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

The alternative adjustment increases the zero-stress rate more and reduces
the rupture stress scale more, using:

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
misses a peak or complete-failure error limit by at most 0.03 in normalized
error, the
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

The command-line value `--max-nfev` supplies SciPy's residual-evaluation limit
for **one normal starting guess**, not a total limit for one experimental
curve, all starting guesses, or the whole run. Permitted continuation runs
use the stated multipliers. Finite-difference Jacobian evaluations are not
included in SciPy's reported nfev count [8]; the application can therefore
make more actual residual-function calls than the nfev limit.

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

using the exact normalized improvement
$(C_{\mathrm{best}}-C_{\mathrm{current}})/\max(|C_{\mathrm{best}}|,1)$
for $25$ optimizer callback calls in a row, that starting guess is eligible
for stagnation stopping. This equals a relative improvement when the best
cost exceeds one; below one it is an absolute-cost scale of one. The fitter does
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

Both minimum-evaluation conditions continue to apply, so the actual integer
requirement is $\max(\lceil f_{\mathrm{eval}}n_{\mathrm{eval,max}}\rceil,5N_\theta)$.
In particular, satisfying only

$$
n_{\mathrm{eval}}
\ge
f_{\mathrm{eval}}\,n_{\mathrm{eval,max}},
$$

does not enable stagnation stopping if fewer than $5N_\theta$ evaluations
have been used. After the full minimum is met, the start stops only if the
consecutive stale-count reaches its allowed value.
For normal starts that value is:

$$
25.
$$

For near-complete and near-pass continuations, $n_{\mathrm{eval,max}}$ is
larger, so the same $f_{\mathrm{eval}}$ rule is applied to the continuation's
larger evaluation budget.

SciPy's ftol condition remains disabled. The xtol step-size condition is
set to the float64 spacing at one, $\delta_{\mathrm{fp}}=2^{-52}$. This numerical symbol is not strain.
For the bounded trust-region method, SciPy stops when
$\|\Delta x\|<\delta_{\mathrm{fp}}(\delta_{\mathrm{fp}}+\|x\|)$,
where $x$ is the optimizer's encoded parameter vector [8]. This is a
numerical stopping guard, not a mechanical failure criterion. Disabling
both conditions previously allowed the trust-region radius to underflow
on this dataset. Termination can also occur from the callback above,
the nfev limit, or the bounded solver's
gradient tolerance: gtol is $10^{-12}$ for normal starts and $10^{-15}$ for
the named continuation starts. A numerical termination reason does not
replace the subsequent mechanical curve-quality checks [4,8].

---



## Interpretation and Limitations

- A branch is an effective mechanical load path. Counts are neither literal
  filament counts nor independently measured molecular composition.
- Detection depends on sampling, noise, baseline processing, clipping, the
  0.05-strain exclusion, the spacing rule, and the chosen $L$.
- The 0.05 exclusion for both recruitment and break targets is retained from
  the current implementation and retained by explicit user instruction.
  It is not inferred from the selected CSV. The separate early-response
  fitting rules are also retained; no shared minimum-strain constant was
  set to zero.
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
- The finite-difference sensitivity of a grid-resolved rupture event can
  be zero when the perturbation does not change its recorded step.
  In the recorded default-start check for supplied sample 3, all 54
  rupture-parameter columns were zero under SciPy's default two-point
  differencing, while the complete Jacobian had 107 columns. This is a
  numerical-search limitation, not evidence that rupture parameters are
  physically irrelevant. No smoothing, additional rupture law, or enlarged
  finite-difference step was introduced to conceal that result.
- The inherited simulator fields N0, f_star, and chi do not determine the
  fitted number of binary paths or introduce a surviving-population load
  division in the stress-based rupture equations used by this fitter.
- Source code, including diagnostic field definitions, remains authoritative
  where a historical name could suggest a different physical interpretation.
- The rupture-start initializer now uses the same seeded threshold ordering
  as the simulator. This fixes the previously documented one-index error;
  it does not establish exact initial rupture-time agreement or guarantee
  that optimization finds an acceptable curve.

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
4. The source simulator's constitutive equations, recruitment condition,
   binary path removal, and end-of-step rupture rule are retained.
   Constant-rate numerical evaluation and floating-point arithmetic were
   changed during debugging as specified below. The optional standalone
   demonstration generator is retained and is not used by the fitter.
5. Output locations no longer depend on Git or the current branch name.
   Results go under the selected directory. Source CSV files remain read-only.
6. The current actin/keratin allocation, event cutoffs, residuals, bounds,
   acceptance checks, retry rules, and fixed-seed behavior are retained.
7. NumPy, SciPy, and Matplotlib provide the calculations and plots; openpyxl
   reads optional filtering workbooks. Tkinter provides the desktop pickers.
   No Julia installation, intensity
   file, input/output repository folder, or external analysis script is needed.

### Documentation Accuracy Revisions

The earlier diagram-documentation revision changed no application code, parameter value,
detector, residual, measured data, or acceptance condition. It replaces the
former vague diagram labels with self-contained mechanical diagrams,
shows rupture as irreversible loss of a load path, and states every depicted
recruitment/rupture condition mathematically. The figures are original
drawings of the implemented equations, not reproduced experimental figures.

Descriptions corrected against the code include the smooth slope-loss
coefficient (30, not 10), the distinction between maximum pre-failure stress
and the stress immediately before the latest near-complete rupture, the
experimental mean time interval, per-start evaluation budgets and stopping
normalization, the auxiliary versus branch-counting event detectors, and
the initializer's threshold-draw index mismatch. That mismatch was then
corrected in code during the subsequent debugging described below.
The common reference-area interpretation of path stresses and absence of
finite-strain area/kinematic updates are also stated explicitly as modeling
assumptions and limitations, not represented as experimental findings.

All diagrams are embedded directly in this Markdown file. There is no
separate image directory or diagram-generation script. The Git allowlist
retains only the two application programs, requirements, the two Markdown
documents and .gitignore; local data, output and other additions stay ignored.

Reproduction commands, tested dependency versions, file formats, and
operating instructions are isolated in [HowToRun.md](HowToRun.md).

### Debugging Changes

1. Recruitment strain is consistently written as $\varepsilon_{c,j}$.
   The existing code/JSON field slack_strain is retained; its meaning and
   the detected values are not changed.
2. The rupture-start initializer now reserves the spring's first seeded
   random draw, matching the simulator's Maxwell-branch ordering.
3. The constant-rate simulator evaluates the existing analytical response
   on the same grid and uses stable expm1 arithmetic, as derived above.
   The temporary duplicate reference loop was removed after comparison.
4. Parallel derivative workers no longer print independent progress
   counters. Only the calling process reports its evaluations, and
   completed progress displays the actual number of calls in that process.
   Serial calls include numerical-derivative probes; parallel probes occur
   in workers and are excluded from the main-process count.
5. Starting-guess names and their individual acceptance/rejection reasons
   are printed. Numerical termination is not reported as fit acceptance.
6. A machine-precision step-size guard prevents the reproduced numerical
   underflow. The original dense trust-region solver is retained. An
   alternative LSMR solver was tested, did not resolve the full-run failure,
   and is not selected in production.
7. The measured data, cleaning corrections, event detector, branch-allocation
   rule, constitutive and rupture equations, residuals, parameter bounds,
   and fit-quality conditions were not retuned during these repairs.
8. Model Fitting is explicitly ignored by Git in addition to the root
   allowlist. Local environments and editor settings remain ignored.
9. Stress plots show kPa and dimensionless engineering strain. The retained
   experimental-data plot is no longer titled raw data after cleaning.
   Maxwell activation markers include initially active paths at zero
   strain, so their count is not the delayed keratin count. The separate
   composition legend states the constructed actin and keratin counts.
10. Prediction CSVs and dataset error reports now call prediction_arrays,
    the same calculation used for the fitted curve and study errors.
    Previously those exporters ended simulation at the measured maximum
    strain, while stress fitting simulated through failure_check_eps_max.
    Their different final grid intervals could produce different endpoint
    interpolations. The repair changes reporting, not the optimizer's
    fitted parameters, stress calculation, or acceptance conditions.
11. The existing smooth slope-loss calculation evaluates its identical
    neighbourhoods with NumPy array operations rather than a Python loop.
    The existing L-window drop calculation sorts each experimental curve
    once per residual evaluation instead of once per break target.
    All 390 recorded comparisons across the thirteen supplied curves,
    three starting-vector perturbations per curve, the existing starts,
    and L values 1, 4, and 8 returned exactly equal residual arrays.
    No experimental point, neighbourhood, target, weight, or residual
    equation was removed or changed.

### Local Workflow and Reporting Audit

The nonmechanical comparison uses both fitter.py and study.py at the
L_optimization_study revision
35fdc0522484b194541f81386b7c0c65d2087741, and both programs at the
actin_start_noIntensity revision
a37c5b3329e6ef735615c94d108d85557314a479. These source revisions are
comparison evidence, not instructions to restore their older mechanics.
HPCC execution is outside the present audit.

| Functionality in the preceding programs | Combined implementation and verification |
| --- | --- |
| Independent CSV and output-folder pickers | Both pickers remain independently reachable; status is flushed before blocking selection; cancellation and parent cleanup are tested with mocked dialogs |
| Experimental identifiers, stress corrections, retained measurements | read_experiment_csv preserves the documented schema-specific processing; original files are read-only; exact arrays and checksums are tested |
| Per-curve recruitment and rupture detection before fitting | main calls both detectors before constructing that curve's model; detected-event CSVs and counts are written before optimization |
| Parameter summary and optimizer diagnostics | write_summary retains parameter names, values, and cost; optimizer_result_record retains termination, starts, evaluations, and acceptance diagnostics inside fit.json |
| Predicted measurements and simulated events | write_predictions and write_events remain part of every accepted export; prediction_arrays supplies the same grid as the optimizer and plotted curve |
| Original fitter error summaries | fit_error_metrics, fit_error_profile, and write_dataset_error_outputs retain absolute and percentage errors, peak-fraction errors, distribution plots, and the single-experiment error-versus-strain plot |
| Study metrics and L comparisons | error_metrics, curve/error overlays, and multi-L grouped boxplots remain; study_summary.csv replaces duplicate run-level copies of the same study rows |
| Processing later curves after a failed fit | A run-level failed_fits.csv and per-fit status preserve rejection and execution-error details; an export error retains an already accepted model rather than discarding it |
| Reloading fitted models | Accepted fit.json retains the simulator's model keys; legacy standalone parameter JSON remains supported; rejected/unfinished records are explicitly refused |

The function inventory alone is not evidence that every export is reachable.
End-to-end reporting tests therefore replay stored accepted models and
recorded rejections through main, checking both single-L and multi-L paths,
all default-filtered sample identities, predictions, and failure records.
These are export regressions, not additional experimental fits.

#### Output Consolidation

The default single-L run restores the original fitter's one-folder-per-curve
structure under the chosen output directory. L subdirectories are created
only for an explicitly requested multi-L comparison. Branch counts are
stored in records and legends rather than directory names.

Each fit now has one fit.json containing model parameters and a fit_result
section for branch counts, measured detections, optimizer diagnostics,
processing provenance, metrics, and error details. One shared run.json
contains selections, settings, fit paths, and status counts. Separate
best_params.json, optimizer_result.json, branch_counts.json, selection.json,
and failure JSON copies are no longer emitted by main. CSV measurements,
parameter summaries, event tables, and comparison reports are retained.
JSON replacement is atomic and CSV output explicitly uses UTF-8.
Undefined diagnostic values become JSON null; non-finite model parameters
raise an error and are not silently repaired.

Accepted records save the actual simulation step and upper strain used
for their predictions, preserving the seed object's earlier grid settings
separately under fit_result.parameter_file_simulation. This corrects
reload metadata; it does not change the optimization grid or accepted
model parameters. Existing result directories are not moved or cleared.
Detailed file locations and status meanings are in
[HowToRun.md](HowToRun.md#results).

#### Plot Format

The fit plot follows the actual L_optimization_study:study.py
plot_fit_like implementation: one 12-by-5-inch stress-strain axis,
Times New Roman 11-point text, black measured points, a red model curve,
pale vertical dashed activation/rupture lines, a blue complete-failure
marker, and an in-axis legend. The label additions are explicit units and
the requested actin/keratin/spring counts. All plotted data, model and
event coordinates are checked against the source calculation. The
previously introduced separate event strip and external fit legend were
not the L-study format and have been removed. Original fitter boxplot
layout and colours are also retained. No change to plot layout is used
to conceal a discrepancy between the model and measurements.

#### Intentionally Excluded Legacy Routes

Git-branch-dependent output folders remain removed because results must
go to the selected folder independently of repository state. The old
manual branch-count fitting route is not reinstated. The L-study helpers
expanded_recruitment_events, recruited_count_from_total_branch_count, and
unresolved_extra_recruitment_strain implement obsolete branch allocation,
not missing reporting functionality; restoring them would contradict the
present actin/keratin construction. The present event cutoffs, mechanics,
residuals, bounds, retries, and acceptance tests were not changed during
this reporting audit.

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

[9] NumPy. **numpy.expm1 reference.**
https://numpy.org/doc/stable/reference/generated/numpy.expm1.html.
Numerical evaluation of $\exp(x)-1$ near zero; not a constitutive-model
reference.

[10] NIST/SEMATECH. **Related Distributions.**
https://www.itl.nist.gov/div898/handbook/eda/section3/eda362.htm.
Survival-function and integrated-rate identities; not evidence for this
model's mechanical path assignments.

[11] NIST/SEMATECH. **Exponential Distribution.**
https://www.itl.nist.gov/div898/handbook/eda/section3/eda3667.htm.
The inverse-survival identity $-\ln U$ for the standard exponential
distribution; not a fitted critical stress or a new material constant.

Implementation evidence: [fitter.py](fitter.py) and
[simulator.py](simulator.py). Experimental processing constants are inherited
from the supplied OlderCurveDataAnalysis.py functions identified above;
their local code provenance is distinct from independent calibration evidence.
