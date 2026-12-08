#!/usr/bin/env python3
"""
Parallel spring-Maxwell simulator with slack recruitment and path rupture.

The separate spring and all Maxwell branches share the imposed strain.
Each path has its own intact/broken state and stress-dependent rupture rate.
Maxwell recruitment strain epsilon_{c,j} is stored as slack_strain.

Standalone launch opens parameter-file and output-folder pickers.
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import math
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


DEFAULT_SLACK_MIN = 0.5
DEFAULT_SLACK_MAX = 1.5
MIN_RECRUITMENT_STRAIN = 0.05
DEFAULT_FRACTURE_K0 = 1.7e-9
DEFAULT_FRACTURE_SIGMA_C = 3.5


def triangular_slack_distribution(
    slack_min: float = DEFAULT_SLACK_MIN,
    slack_max: float = DEFAULT_SLACK_MAX,
    n: Optional[int] = None,
) -> tuple[np.ndarray, np.ndarray]:
    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        raise ValueError("An explicit nonnegative integer branch count is required")
    if not math.isfinite(slack_min) or slack_min < 0.0:
        raise ValueError("slack_min must be nonnegative")
    if not math.isfinite(slack_max) or slack_max <= slack_min:
        raise ValueError("slack_max must be greater than slack_min")

    if n == 0:
        return np.empty(0), np.empty(0)
    thresholds = np.linspace(slack_min, slack_max, n + 2, dtype=float)[1:-1]
    midpoint = 0.5 * (slack_min + slack_max)
    raw = np.where(thresholds <= midpoint, thresholds - slack_min, slack_max - thresholds)
    raw = np.maximum(raw, 0.0)
    weights = raw / np.sum(raw)
    return thresholds, weights


def make_duque_style_branches(
    recruited_branch_count: int,
    non_slacked_K: float = 6.0,
    non_slacked_eta: float = 20.0,
    recruited_K: float = 30.0,
    recruited_eta: float = 30.0,
    slack_min: float = DEFAULT_SLACK_MIN,
    slack_max: float = DEFAULT_SLACK_MAX,
    non_slacked_k0: float = DEFAULT_FRACTURE_K0,
    non_slacked_sigma_c: float = DEFAULT_FRACTURE_SIGMA_C,
    recruited_k0: float = DEFAULT_FRACTURE_K0,
    recruited_sigma_c: float = DEFAULT_FRACTURE_SIGMA_C,
) -> List["SlackMaxwellBranch"]:
    thresholds, _weights = triangular_slack_distribution(slack_min, slack_max, recruited_branch_count)
    branches = [
        SlackMaxwellBranch(
            K=non_slacked_K,
            eta=non_slacked_eta,
            slack_strain=0.0,
            k0=non_slacked_k0,
            sigma_c=non_slacked_sigma_c,
        )
    ]
    branches.extend(
        SlackMaxwellBranch(
            K=float(recruited_K),
            eta=float(recruited_eta),
            slack_strain=float(threshold),
            k0=float(recruited_k0),
            sigma_c=float(recruited_sigma_c),
        )
        for threshold in thresholds
    )
    return branches


@dataclass
class ElasticParameters:
    """Zero-slack elastic spring; its intact state is tracked separately."""

    K0: float = 2.0


@dataclass
class SlackMaxwellBranch:
    """One linear Maxwell branch with recruitment strain epsilon_{c,j}."""

    K: float
    eta: float
    slack_strain: float
    k0: float = DEFAULT_FRACTURE_K0
    sigma_c: float = DEFAULT_FRACTURE_SIGMA_C


@dataclass
class FractureParameters:
    """Stress-based rupture parameters."""

    N0: int = 500
    k0: float = DEFAULT_FRACTURE_K0
    sigma_c: float = DEFAULT_FRACTURE_SIGMA_C
    f_star: float = 25.0
    chi: float = 1.0


@dataclass
class SimulationOptions:
    """Numerical controls."""

    eps_max: float = 1.25
    d_eps: float = 0.002
    seed: Optional[int] = 1


@dataclass
class ModelParameters:
    """Complete parameter set for the Yash-modified model."""

    elastic: ElasticParameters = field(default_factory=ElasticParameters)
    branches: List[SlackMaxwellBranch] = field(default_factory=list)
    fracture: FractureParameters = field(default_factory=FractureParameters)
    simulation: SimulationOptions = field(default_factory=SimulationOptions)


@dataclass
class SimulationTrace:
    """One simulated stress-strain trace."""

    strain_rate: float
    strain: np.ndarray
    time: np.ndarray
    stress: np.ndarray
    gamma: np.ndarray
    branch_sum_stress: np.ndarray
    elastic_stress: np.ndarray
    maxwell_stress: np.ndarray
    gamma_maxwell: np.ndarray
    elastic_bond_fraction: np.ndarray
    mean_maxwell_bond_fraction: np.ndarray
    min_maxwell_bond_fraction: np.ndarray
    n_surviving: np.ndarray
    n_broken: np.ndarray
    p_break: np.ndarray
    k_off: np.ndarray
    elastic_bond_force: np.ndarray
    active_branches: np.ndarray
    spring_break: float
    branch_break: np.ndarray
    branch_recruit: np.ndarray
    summary: Dict[str, float]


def load_params_from_json(path: Path, *, build_default_branches: bool = True) -> ModelParameters:
    """Load a simulation model or a branch-free seed for event-based fitting."""
    data = json.loads(path.read_text())
    if not isinstance(data, dict):
        raise ValueError("A parameter file must contain a JSON object")
    if "fit_result" in data and (
        not isinstance(data["fit_result"], dict) or data["fit_result"].get("accepted") is not True
    ):
        raise ValueError("This fit record contains no accepted model parameters")
    if build_default_branches and "branches" not in data:
        raise ValueError("Simulation requires an explicit branches list; select an accepted fit.json")
    params = ModelParameters(branches=[])
    if "elastic" in data:
        params.elastic = ElasticParameters(**data["elastic"])
    if "branches" in data:
        params.branches = [SlackMaxwellBranch(**branch) for branch in data["branches"]]
    if "fracture" in data:
        fracture_data = dict(data["fracture"])
        if "f_c" in fracture_data and "sigma_c" not in fracture_data:
            fracture_data["sigma_c"] = fracture_data.pop("f_c")
        else:
            fracture_data.pop("f_c", None)
        params.fracture = FractureParameters(**{**asdict(params.fracture), **fracture_data})
    if "simulation" in data:
        params.simulation = SimulationOptions(**{**asdict(params.simulation), **data["simulation"]})
    return params


def save_params_to_json(params: ModelParameters, path: Path) -> None:
    path.write_text(json.dumps(asdict(params), indent=2))


class YashSlackMaxwellFractureModel:
    """Slack-recruited Maxwell model with path-level rupture."""

    def __init__(self, params: Optional[ModelParameters] = None) -> None:
        self.params = copy.deepcopy(params) if params is not None else ModelParameters()
        self._validate()
        self._refresh_branch_arrays()

    @property
    def n0(self) -> int:
        return self.params.fracture.N0

    def _validate(self) -> None:
        if not math.isfinite(self.params.elastic.K0) or self.params.elastic.K0 < 0.0:
            raise ValueError("elastic.K0 must be nonnegative")
        if not self.params.branches:
            raise ValueError("at least one Maxwell branch is required")
        for idx, branch in enumerate(self.params.branches):
            if any(not math.isfinite(value) for value in (branch.K, branch.eta, branch.slack_strain, branch.k0, branch.sigma_c)):
                raise ValueError(f"branches[{idx}] parameters must be finite")
            if branch.K <= 0.0:
                raise ValueError(f"branches[{idx}].K must be positive")
            if branch.eta <= 0.0:
                raise ValueError(f"branches[{idx}].eta must be positive")
            if branch.slack_strain < 0.0:
                raise ValueError(f"branches[{idx}].slack_strain must be nonnegative")
            if branch.k0 < 0.0:
                raise ValueError(f"branches[{idx}].k0 must be nonnegative")
            if branch.sigma_c <= 0.0:
                raise ValueError(f"branches[{idx}].sigma_c must be positive")
            if 0.0 < branch.slack_strain < MIN_RECRUITMENT_STRAIN:
                raise ValueError(
                    f"branches[{idx}].slack_strain must be zero or at least {MIN_RECRUITMENT_STRAIN}"
                )
        f = self.params.fracture
        if not isinstance(f.N0, int) or isinstance(f.N0, bool) or f.N0 <= 0:
            raise ValueError("fracture.N0 must be positive")
        if not math.isfinite(f.k0) or f.k0 < 0.0:
            raise ValueError("fracture.k0 must be nonnegative")
        if not math.isfinite(f.sigma_c) or f.sigma_c <= 0.0:
            raise ValueError("fracture.sigma_c must be positive")
        s = self.params.simulation
        if not math.isfinite(s.eps_max) or s.eps_max <= 0.0:
            raise ValueError("simulation.eps_max must be positive")
        if not math.isfinite(s.d_eps) or s.d_eps <= 0.0:
            raise ValueError("simulation.d_eps must be positive")
        if s.seed is not None and (not isinstance(s.seed, int) or isinstance(s.seed, bool) or s.seed < 0):
            raise ValueError("simulation.seed must be a nonnegative integer or null")

    def _refresh_branch_arrays(self) -> None:
        self.branch_K = np.asarray([branch.K for branch in self.params.branches], dtype=float)
        self.branch_eta = np.asarray([branch.eta for branch in self.params.branches], dtype=float)
        self.branch_slack = np.asarray([branch.slack_strain for branch in self.params.branches], dtype=float)
        self.branch_k0 = np.asarray([branch.k0 for branch in self.params.branches], dtype=float)
        self.branch_sigma_c = np.asarray([branch.sigma_c for branch in self.params.branches], dtype=float)

    def make_strain_grid(self, eps_max: Optional[float] = None, d_eps: Optional[float] = None) -> np.ndarray:
        eps_max = self.params.simulation.eps_max if eps_max is None else float(eps_max)
        d_eps = self.params.simulation.d_eps if d_eps is None else float(d_eps)
        if not math.isfinite(eps_max) or eps_max <= 0 or not math.isfinite(d_eps) or d_eps <= 0:
            raise ValueError("eps_max and d_eps must be finite and positive")
        if not math.isfinite(eps_max / d_eps) or eps_max / d_eps >= np.iinfo(np.intp).max - 1:
            raise ValueError("The requested strain grid exceeds the addressable array size")
        n_steps = int(math.floor(eps_max / d_eps)) + 1
        grid = np.linspace(0.0, d_eps * (n_steps - 1), n_steps)
        if grid[-1] < eps_max - 1.0e-15:
            grid = np.append(grid, eps_max)
        else:
            grid[-1] = eps_max
        return grid

    def initial_active_branch_count(self) -> float:
        return float(np.count_nonzero(self.branch_slack <= 0.0))

    @staticmethod
    def _active_update(sigma_prev: float, branch: SlackMaxwellBranch, strain_rate: float, dt: float) -> float:
        if dt <= 0.0:
            return sigma_prev
        loading_fraction = -math.expm1(-(branch.K / branch.eta) * dt)
        return sigma_prev * math.exp(-(branch.K / branch.eta) * dt) + branch.eta * strain_rate * loading_fraction

    @staticmethod
    def _dashpot_update_active(
        dashpot_prev: float,
        sigma_prev: float,
        sigma_next: float,
        branch: SlackMaxwellBranch,
        strain_rate: float,
        dt: float,
    ) -> float:
        if dt <= 0.0:
            return dashpot_prev
        loading_fraction = -math.expm1(-(branch.K / branch.eta) * dt)
        return dashpot_prev + strain_rate * dt + ((sigma_prev - branch.eta * strain_rate) / branch.K) * loading_fraction

    def advance_branch_states(
        self,
        eps_prev: float,
        eps_next: float,
        strain_rate: float,
        dt: float,
        branch_stresses: np.ndarray,
        dashpot_strains: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
        next_stresses = branch_stresses.copy()
        next_dashpots = dashpot_strains.copy()
        elastic_prev = eps_prev - dashpot_strains
        elastic_next_trial = eps_next - dashpot_strains

        active_at_start = (self.branch_slack <= 0.0) | (elastic_prev > self.branch_slack)
        active_at_end = (self.branch_slack <= 0.0) | (elastic_next_trial > self.branch_slack)
        active_count = float(np.count_nonzero(active_at_end))

        inactive_mask = ~active_at_end
        next_dashpots[inactive_mask] = dashpot_strains[inactive_mask] + (
            branch_stresses[inactive_mask] / self.branch_eta[inactive_mask]
        ) * dt

        active_dt = np.zeros_like(branch_stresses, dtype=float)
        active_dt[active_at_start & active_at_end] = dt
        crossing_mask = active_at_end & ~active_at_start
        recruit = np.full_like(branch_stresses, math.nan, dtype=float)
        active_strain = eps_next - dashpot_strains[crossing_mask] - self.branch_slack[crossing_mask]
        active_dt[crossing_mask] = np.clip(active_strain / strain_rate, 0.0, dt)
        recruit[crossing_mask] = eps_next - active_strain
        inactive_dt = dt - active_dt

        active_mask = active_at_end
        dashpot_mid = dashpot_strains[active_mask] + (
            branch_stresses[active_mask] / self.branch_eta[active_mask]
        ) * inactive_dt[active_mask]
        loading_fraction = -np.expm1(-(self.branch_K[active_mask] / self.branch_eta[active_mask]) * active_dt[active_mask])
        sigma_next = branch_stresses[active_mask] * np.exp(
            -(self.branch_K[active_mask] / self.branch_eta[active_mask]) * active_dt[active_mask]
        ) + self.branch_eta[active_mask] * strain_rate * loading_fraction

        next_stresses[active_mask] = sigma_next
        next_dashpots[active_mask] = dashpot_mid + strain_rate * active_dt[active_mask] + (
            (branch_stresses[active_mask] - self.branch_eta[active_mask] * strain_rate)
            / self.branch_K[active_mask]
        ) * loading_fraction

        return next_stresses, next_dashpots, active_count, recruit, active_dt

    def load_path_bond_force(self, path_stress: float, bond_fraction: float) -> float:
        return abs(float(path_stress))

    def maxwell_branch_bond_forces(self, branch_stresses: np.ndarray, branch_bond_fraction: np.ndarray) -> np.ndarray:
        return np.abs(branch_stresses)

    def initial_branch_bond_fractions(self) -> np.ndarray:
        fractions = np.ones(len(self.params.branches), dtype=float)
        if fractions.size:
            fractions[0] = 1.0
        return fractions

    def initial_branch_counts(self) -> np.ndarray:
        counts = np.full(len(self.params.branches), self.n0, dtype=int)
        if counts.size:
            counts[0] = self.n0
        return counts

    def remaining_maxwell_stress(self, branch_stresses: np.ndarray, branch_bond_fraction: np.ndarray) -> float:
        if branch_stresses.size == 0:
            return 0.0
        return float(np.sum(branch_bond_fraction * branch_stresses))

    def mean_maxwell_bond_fraction(self, branch_bond_fraction: np.ndarray) -> float:
        if branch_bond_fraction.size == 0:
            return 1.0
        return float(np.mean(branch_bond_fraction))

    def min_maxwell_bond_fraction(self, branch_bond_fraction: np.ndarray) -> float:
        if branch_bond_fraction.size == 0:
            return 1.0
        return float(np.min(branch_bond_fraction))

    def koff(self, bond_force: float) -> float:
        f = self.params.fracture
        exponent = np.clip(abs(float(bond_force)) / max(f.sigma_c, 1.0e-15), -700.0, 700.0)
        return f.k0 * float(np.exp(exponent))

    def koff_array(self, branch_forces: np.ndarray) -> np.ndarray:
        branch_forces = np.asarray(branch_forces, dtype=float)
        sigma_c = np.maximum(self.branch_sigma_c, 1.0e-15)
        exponent = np.clip(np.abs(branch_forces) / sigma_c, -700.0, 700.0)
        return self.branch_k0 * np.exp(exponent)

    def rupture_thresholds(self, count: int) -> np.ndarray:
        seed = self.params.simulation.seed
        rng = np.random.default_rng(seed)
        u_values = rng.uniform(np.finfo(float).tiny, 1.0, size=count)
        return -np.log(u_values)

    @staticmethod
    def monte_carlo_failure_probability(k_off: np.ndarray | float, dt: float) -> np.ndarray | float:
        probability = np.clip(np.asarray(k_off, dtype=float) * dt, 0.0, 1.0)
        if np.isscalar(k_off):
            return float(probability)
        return probability

    def _summarize(
        self,
        strain_rate: float,
        strain: np.ndarray,
        stress: np.ndarray,
        elastic_bond_fraction: np.ndarray,
        mean_maxwell_bond_fraction: np.ndarray,
        n_broken: np.ndarray,
        first_break_strain: float,
        failure_strain: float,
    ) -> Dict[str, float]:
        peak_index = int(np.argmax(stress))
        return {
            "strain_rate": float(strain_rate),
            "peak_stress": float(stress[peak_index]),
            "peak_strain": float(strain[peak_index]),
            "first_break_strain": float(first_break_strain),
            "failure_strain": float(failure_strain),
            "final_elastic_bond_fraction": float(elastic_bond_fraction[-1]),
            "final_mean_maxwell_bond_fraction": float(mean_maxwell_bond_fraction[-1]),
            "failure_occurred": float(np.isfinite(failure_strain)),
            "largest_break_step": float(np.max(n_broken)),
            "num_break_steps": float(np.count_nonzero(n_broken > 0)),
        }

    def simulate_mean_field(
        self,
        strain_rate: float,
        eps_max: Optional[float] = None,
        d_eps: Optional[float] = None,
    ) -> SimulationTrace:
        if not math.isfinite(strain_rate) or strain_rate <= 0.0:
            raise ValueError("strain_rate must be finite and positive")
        strain = self.make_strain_grid(eps_max, d_eps)
        time = strain / strain_rate
        dt = np.diff(strain) / strain_rate
        count = len(self.params.branches)

        # Under positive constant-rate loading, a zero-stress path recruits once.
        extension = np.maximum(strain[:, None] - self.branch_slack, 0.0)
        exponent = extension * (self.branch_K / self.branch_eta) / strain_rate
        branch_stress = (self.branch_eta * strain_rate) * (-np.expm1(-exponent))
        active_dt = np.maximum(
            strain[1:, None] - np.maximum(strain[:-1, None], self.branch_slack), 0.0
        ) / strain_rate
        thresholds = self.rupture_thresholds(1 + count)

        def remaining_paths(rates, durations, assigned):
            increments = np.zeros_like(rates, dtype=float)
            # Only first crossing matters. Capping a positive increment at h
            # preserves that crossing and prevents irrelevant post-break overflow.
            with np.errstate(over="ignore"):
                np.multiply(rates, durations, out=increments, where=durations > 0.0)
            np.minimum(increments, assigned, out=increments)
            alive = np.ones((strain.size,) + increments.shape[1:], dtype=bool)
            alive[1:] = np.cumsum(increments, axis=0) < assigned
            return alive

        branch_alive = remaining_paths(self.koff_array(branch_stress[1:]), active_dt, thresholds[1:])
        elastic = self.params.elastic.K0 * strain
        spring_rates = self.params.fracture.k0 * np.exp(np.clip(
            np.abs(elastic[1:]) / max(self.params.fracture.sigma_c, 1.0e-15), -700.0, 700.0
        ))
        spring_alive = remaining_paths(spring_rates, dt, thresholds[0])
        elastic_fraction = spring_alive.astype(float)
        maxwell = np.sum(branch_stress * branch_alive, axis=1)
        gamma_maxwell = np.sum(branch_stress, axis=1)
        stress = elastic_fraction * elastic + maxwell
        gamma = elastic + gamma_maxwell

        broken = ~branch_alive
        has_broken = np.any(broken, axis=0)
        first_break_index = np.argmax(broken, axis=0)
        branch_break = np.where(has_broken, strain[first_break_index], math.nan)
        spring_break_indices = np.flatnonzero(~spring_alive)
        spring_break = float(strain[spring_break_indices[0]]) if spring_break_indices.size else math.nan
        recruited = (self.branch_slack <= 0.0) | (strain[-1] > self.branch_slack)
        branch_recruit = np.where(recruited, self.branch_slack, math.nan)
        active = np.count_nonzero(
            (self.branch_slack <= 0.0) | (strain[:, None] > self.branch_slack), axis=1
        ).astype(float)
        n_surviving = elastic_fraction + np.sum(branch_alive, axis=1)
        n_broken = np.zeros(strain.size)
        n_broken[1:] = n_surviving[:-1] - n_surviving[1:]
        break_steps = np.flatnonzero(n_broken > 0)
        first_break = float(strain[break_steps[0]]) if break_steps.size else math.nan
        failure_steps = np.flatnonzero(n_surviving <= 0)
        failure = float(strain[failure_steps[0]]) if failure_steps.size else math.nan
        mean_fraction = np.mean(branch_alive, axis=1) if count else np.ones(strain.size)
        min_fraction = np.min(branch_alive, axis=1).astype(float) if count else np.ones(strain.size)
        probability = np.zeros(strain.size)
        probability[1:] = -np.expm1(-spring_rates * dt)
        off_rate = np.zeros(strain.size)
        off_rate[1:] = spring_rates
        summary = self._summarize(strain_rate, strain, stress, elastic_fraction,
                                  mean_fraction, n_broken, first_break, failure)
        return SimulationTrace(
            strain_rate=strain_rate, strain=strain, time=time, stress=stress,
            gamma=gamma, branch_sum_stress=stress.copy(), elastic_stress=elastic,
            maxwell_stress=maxwell, gamma_maxwell=gamma_maxwell,
            elastic_bond_fraction=elastic_fraction, mean_maxwell_bond_fraction=mean_fraction,
            min_maxwell_bond_fraction=min_fraction, n_surviving=n_surviving, n_broken=n_broken,
            p_break=probability, k_off=off_rate, elastic_bond_force=np.abs(elastic),
            active_branches=active, spring_break=spring_break, branch_break=branch_break,
            branch_recruit=branch_recruit, summary=summary,
        )

    def simulate_discrete(
        self,
        strain_rate: float,
        eps_max: Optional[float] = None,
        d_eps: Optional[float] = None,
        seed: Optional[int] = None,
    ) -> SimulationTrace:
        original_seed = self.params.simulation.seed
        if seed is not None:
            self.params.simulation.seed = seed
        try:
            return self.simulate_mean_field(strain_rate, eps_max=eps_max, d_eps=d_eps)
        finally:
            self.params.simulation.seed = original_seed



def write_trace_csv(path: Path, trace: SimulationTrace) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "strain_rate",
                "time",
                "strain",
                "stress",
                "Gamma",
                "branch_sum_stress",
                "elastic_stress",
                "maxwell_stress",
                "Gamma_maxwell",
                "elastic_path_bond_fraction",
                "mean_maxwell_branch_bond_fraction",
                "min_maxwell_branch_bond_fraction",
                "total_path_bonds_surviving",
                "total_path_bonds_broken",
                "elastic_path_bond_p_break",
                "elastic_path_bond_k_off",
                "elastic_path_bond_force",
                "active_branches",
            ]
        )
        for row in zip(
            np.full_like(trace.strain, trace.strain_rate),
            trace.time,
            trace.strain,
            trace.stress,
            trace.gamma,
            trace.branch_sum_stress,
            trace.elastic_stress,
            trace.maxwell_stress,
            trace.gamma_maxwell,
            trace.elastic_bond_fraction,
            trace.mean_maxwell_bond_fraction,
            trace.min_maxwell_bond_fraction,
            trace.n_surviving,
            trace.n_broken,
            trace.p_break,
            trace.k_off,
            trace.elastic_bond_force,
            trace.active_branches,
        ):
            writer.writerow(row)


def finite_events(values: np.ndarray) -> np.ndarray:
    events = np.asarray(values, dtype=float)
    return events[np.isfinite(events)]


def limit_events_to_failure(events: np.ndarray, failure_strain: float) -> np.ndarray:
    if np.isfinite(failure_strain):
        return events[events <= failure_strain]
    return events


def add_event_lines(ax, trace: SimulationTrace) -> None:
    failure_strain = float(trace.summary.get("failure_strain", math.nan))
    break_strains = finite_events(
        np.concatenate(
            (
                np.asarray([trace.spring_break], dtype=float),
                np.asarray(trace.branch_break, dtype=float),
            )
        )
    )
    recruit_strains = finite_events(trace.branch_recruit)
    break_strains = limit_events_to_failure(break_strains, failure_strain)
    recruit_strains = limit_events_to_failure(recruit_strains, failure_strain)
    if break_strains.size == 0:
        ax.plot([], [], color="black", linestyle="--", linewidth=1.5, alpha=0.2, label="Branch broke (0)")
    for idx, eps in enumerate(np.sort(break_strains)):
        ax.axvline(
            float(eps),
            color="black",
            linestyle="--",
            linewidth=1.5,
            alpha=0.2,
            label=f"Branch broke ({break_strains.size})" if idx == 0 else None,
        )
    if recruit_strains.size == 0:
        ax.plot([], [], color="red", linestyle="--", linewidth=1.5, alpha=0.2, label="Branch recruited (0)")
    for idx, eps in enumerate(np.sort(recruit_strains)):
        ax.axvline(
            float(eps),
            color="red",
            linestyle="--",
            linewidth=1.5,
            alpha=0.2,
            label=f"Branch recruited ({recruit_strains.size})" if idx == 0 else None,
        )
    if not np.isfinite(failure_strain):
        ax.plot([], [], color="blue", linestyle="-", marker="*", markersize=4, linewidth=1.5, alpha=0.2, label="Complete failure not reached")
        return
    ymin, ymax = ax.get_ylim()
    y_values = np.linspace(ymin, ymax, 9)
    ax.plot(
        np.full_like(y_values, failure_strain, dtype=float),
        y_values,
        color="blue",
        linestyle="-",
        marker="*",
        markersize=4,
        linewidth=1.5,
        alpha=0.2,
        label="Complete failure reached",
    )
    ax.set_ylim(ymin, ymax)


def plot_trace(path: Path, trace: SimulationTrace) -> None:
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, axes = plt.subplots(3, 1, figsize=(7, 8), sharex=True)
        axes[0].plot(trace.strain, trace.gamma, color="black", label="Gamma")
        axes[0].plot(trace.strain, trace.branch_sum_stress, color="red", label="sum of surviving load paths")
        add_event_lines(axes[0], trace)
        axes[0].set_ylabel("Stress")
        axes[0].legend(frameon=False)

        axes[1].plot(trace.strain, trace.active_branches, color="black")
        axes[1].set_ylabel("Active branches")

        axes[2].plot(trace.strain, trace.mean_maxwell_bond_fraction, color="black", label="mean Maxwell branch bond fraction")
        axes[2].plot(trace.strain, trace.elastic_bond_fraction, color="red", label="elastic path bond fraction")
        axes[2].set_xlabel("Strain")
        axes[2].set_ylabel("Remaining fraction")
        axes[2].legend(frameon=False)

        for ax in axes:
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.grid(True)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the curve-driven spring-Maxwell rupture model from saved parameters.")
    parser.add_argument("--config", type=Path, default=None, help="Optional JSON parameter file.")
    parser.add_argument("--output-dir", type=Path, default=None, help="Output folder; opens a picker when omitted.")
    parser.add_argument("--strain-rate", type=float, default=None, help="Override saved fit strain rate; bare parameter files default to 0.5/s.")
    parser.add_argument("--eps-max", type=float, default=None, help="Optional maximum strain override.")
    parser.add_argument("--d-eps", type=float, default=None, help="Optional strain increment override.")
    parser.add_argument("--seed", type=int, default=None, help="Optional override of the saved rupture-threshold seed.")
    parser.add_argument(
        "--mode",
        choices=["mean-field", "discrete"],
        default="mean-field",
        help="Legacy mode names; both use the same seeded binary-path rupture algorithm.",
    )
    return parser


def choose_simulation_path(folder: bool) -> Path:
    import tkinter as tk
    from tkinter import filedialog
    root = tk.Tk()
    try:
        root.withdraw()
        root.attributes("-topmost", True)
        root.update()
        selected = (filedialog.askdirectory(parent=root, title="Choose simulation output folder", mustexist=True)
                    if folder else filedialog.askopenfilename(parent=root, title="Choose accepted model parameters",
                        filetypes=[("JSON parameters", "*.json")]))
    finally:
        root.destroy()
    if not selected:
        raise SystemExit("Selection cancelled; no simulation was run.")
    return Path(selected)


def main(argv: Optional[Iterable[str]] = None) -> None:
    raw = list(sys.argv[1:] if argv is None else argv)
    args = build_arg_parser().parse_args(raw)
    if args.config is None:
        args.config = choose_simulation_path(False)
    if not any(arg == "--output-dir" or arg.startswith("--output-dir=") for arg in raw):
        args.output_dir = choose_simulation_path(True)
    params = load_params_from_json(args.config)
    if args.strain_rate is None:
        metadata = json.loads(args.config.read_text(encoding="utf-8")).get("fit_result", {})
        args.strain_rate = metadata.get("strain_rate", 0.5)
    if args.eps_max is not None:
        params.simulation.eps_max = args.eps_max
    if args.d_eps is not None:
        params.simulation.d_eps = args.d_eps
    if args.seed is not None:
        params.simulation.seed = args.seed

    model = YashSlackMaxwellFractureModel(params)
    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.mode == "mean-field":
        trace = model.simulate_mean_field(args.strain_rate)
    else:
        trace = model.simulate_discrete(args.strain_rate, seed=args.seed)

    save_params_to_json(params, out_dir / "parameters.json")
    write_trace_csv(out_dir / "trace.csv", trace)
    (out_dir / "summary.json").write_text(json.dumps(trace.summary, indent=2))
    plot_trace(out_dir / "trace_plot.png", trace)
    print(f"Wrote outputs to {out_dir}")


if __name__ == "__main__":
    main()
