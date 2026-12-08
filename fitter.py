#!/usr/bin/env python3
"""Fit the historical L-study model with curve-detected recruitment and rupture."""

from __future__ import annotations

import argparse
import copy
import csv
from dataclasses import asdict
from datetime import date, datetime
import hashlib
import io
import inspect
import json
import math
import multiprocessing
import os
import re
import sys
import tempfile
import time
import traceback
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.optimize import least_squares

from simulator import (
    MIN_RECRUITMENT_STRAIN,
    ModelParameters,
    SlackMaxwellBranch,
    YashSlackMaxwellFractureModel,
    load_params_from_json,
    make_duque_style_branches,
    save_params_to_json,
)


def arg_was_given(argv: Sequence[str], name: str) -> bool:
    return any(arg == name or arg.startswith(f"{name}=") for arg in argv)


def choose_file(title: str, filetypes: Sequence[tuple[str, str]]) -> Path:
    try:
        import tkinter as tk
        from tkinter import filedialog
    except Exception as exc:
        raise SystemExit(
            f"Could not open a file picker ({exc}). On HPCC or a terminal-only session, "
            "give the file path in the command instead."
        ) from exc

    root = None
    try:
        root = tk.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        root.update()
        selected = filedialog.askopenfilename(parent=root, title=title, filetypes=list(filetypes))
    except Exception as exc:
        raise SystemExit(
            f"Could not open a file picker ({exc}). On HPCC or a terminal-only session, "
            "give the file path in the command instead."
        ) from exc
    finally:
        try:
            root.destroy()
        except Exception:
            pass
    if not selected:
        raise SystemExit("No file selected.")
    return Path(selected)


def choose_folder(title: str) -> Path:
    try:
        import tkinter as tk
        from tkinter import filedialog
    except Exception as exc:
        raise SystemExit(
            f"Could not open a folder picker ({exc}). On HPCC or a terminal-only session, "
            "give the folder path in the command instead."
        ) from exc

    root = None
    try:
        root = tk.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        root.update()
        selected = filedialog.askdirectory(parent=root, title=title, mustexist=True)
    except Exception as exc:
        raise SystemExit(
            f"Could not open a folder picker ({exc}). On HPCC or a terminal-only session, "
            "give the folder path in the command instead."
        ) from exc
    finally:
        try:
            root.destroy()
        except Exception:
            pass
    if not selected:
        raise SystemExit("No folder selected.")
    return Path(selected)


CSV_STRAIN_SCALE = 0.01
LEGACY_STRESS_DIVISORS = {0: 5.774328, 1: 18.73362}
ERROR_STRESS_FRACTIONS = (0.30, 0.50, 0.75)
PEAK_STRAIN_WEIGHT = 500.0
PEAK_STRESS_WEIGHT = 500.0
FINAL_STRESS_WEIGHT = 150.0
COMPLETE_FAILURE_STRAIN_WEIGHT = 140.0
COMPLETE_FAILURE_STRESS_WEIGHT = 100.0
PRE_FAILURE_PEAK_OVERSHOOT_WEIGHT = COMPLETE_FAILURE_STRESS_WEIGHT
EVENT_ALIGNMENT_WEIGHT = 6.0
BRANCH_FAILURE_FRACTION_TARGET = 1.00
BRANCH_FAILURE_ACCEPTANCE_WEIGHT = 80.0
BRANCH_FAILURE_COMPLETION_WEIGHT = 15.0
ACCEPTED_UNBROKEN_MAXWELL_BRANCHES = 1
SLOPE_SHAPE_WEIGHT = 1.0
AREA_SHAPE_WEIGHT = 5.0
PRE_PEAK_LOW_STRESS_WEIGHT = 60.0
ZERO_STRESS_WEIGHT = PRE_PEAK_LOW_STRESS_WEIGHT
ZERO_STRESS_START_STRAIN = 0.10
ZERO_STRESS_END_STRAIN_FRACTION = 0.90
ZERO_STRESS_THRESHOLD = 1.0e-4
PRE_PEAK_LOW_STRESS_EXP_FRACTION = 0.10
PRE_PEAK_LOW_STRESS_SIM_FRACTION = 0.70
PRE_PEAK_LOW_STRESS_STRAIN_FRACTION = 0.90
PRE_PEAK_HIGH_STRESS_WEIGHT = 60.0
PRE_PEAK_HIGH_STRESS_EXP_FRACTION = 0.10
PRE_PEAK_HIGH_STRESS_SIM_FACTOR = 2.0
PRE_PEAK_HIGH_STRESS_STRAIN_FRACTION = 0.98
EARLY_LOADING_OVERSHOOT_WEIGHT = 60.0
EARLY_LOADING_MAX_STRAIN = 0.05
EARLY_LOADING_OVERSHOOT_FACTOR = 1.25
EARLY_BREAK_WEIGHT = 100.0
EARLY_BREAK_MIN_STRAIN = 0.05
STRESS_DROP_ALIGNMENT_WEIGHT = 4.0
L_BREAK_ALIGNMENT_WEIGHT = 3.0
L_BREAK_DROP_WEIGHT = 20.0
L_BREAK_DROP_MISSING_EVENT_PENALTY = 1.0
L_TERMINAL_BREAK_COUNT_WEIGHT = 0.0
NON_SLACKED_INITIAL_TAU_PEAK_FRACTION = 0.30
SEQUENTIAL_START_MAX_STRESS_WEIGHT = 1.5
SEQUENTIAL_START_RECRUITED_TAU_SECTION_FRACTION = 0.30
ACTIVE_TAU_TIME_FACTOR = 5.0
ACTIVE_TAU_WEIGHT = 30.0
TAU_MIN_WEIGHT = 30.0
SMOOTH_RELAXATION_WEIGHT = 30.0
SMOOTH_RELAXATION_RADIUS = 1
SMOOTH_RELAXATION_MIN_NEGATIVE_COUNT = 2
SMOOTH_RELAXATION_BREAK_SKIP_MEDIAN_SPACING_MULTIPLIER = 3.0
ACTIVE_STIFFNESS_WEIGHT = 20.0
STIFFNESS_CAP_POSITIVE_SLOPE_PERCENTILE = 95.0
STIFFNESS_CAP_FACTOR = 1.5
FULL_FAILURE_WINDOW_FRACTION = 0.15
NEAR_COMPLETE_BRANCH_FAILURE_FRACTION = 0.96
MAX_PEAK_STRAIN_ERROR_FRACTION = 0.10
MAX_PEAK_STRESS_ERROR_FRACTION = 0.10
MAX_FAILURE_STRAIN_EARLY_ERROR_FRACTION = 0.10
MAX_FAILURE_STRAIN_LATE_ERROR_FRACTION = 0.15
MAX_FAILURE_STRESS_ERROR_FRACTION = 0.10
MIN_ACCEPTED_R_SQUARED = 0.0
STAGNATION_ITERATIONS = 25
STAGNATION_RELATIVE_IMPROVEMENT = 1.0e-5
DEFAULT_STAGNATION_MIN_EVALUATION_PERCENT = 5.0
STAGNATION_MIN_EVALUATION_FRACTION = DEFAULT_STAGNATION_MIN_EVALUATION_PERCENT / 100.0
STAGNATION_MIN_EVALUATIONS_PER_PARAMETER = 5
MAX_ADAPTIVE_STARTS = 12
MAX_NEAR_COMPLETE_CONTINUATIONS = 1
MAX_NEAR_PASS_CONTINUATIONS = 2
MAX_EXTENDED_NEAR_PASS_CONTINUATIONS = 1
NEAR_COMPLETE_NFEV_MULTIPLIER = 10
NEAR_COMPLETE_STAGNATION_MULTIPLIER = 10
NEAR_PASS_NFEV_MULTIPLIER = 10
EXTENDED_NEAR_PASS_NFEV_MULTIPLIER = 25
NEAR_PASS_STAGNATION_MULTIPLIER = 10
EXTENDED_NEAR_PASS_STAGNATION_MULTIPLIER = 25
NEAR_PASS_ERROR_MARGIN = 0.03
EXP_COLORS = {
    "AK23-10ug-24h-50um-10um_s": "#850101",
    "AK23-10ug-24h-60um-1um_s": "#fa0202",
    "AK23-2ug-24h-50um-10um_s": "#fa6502",
    "Ctrl-50um-10um_s": "#8b81fc",
    "Ctrl-60um-10um_s": "#0d018c",
    "Ctrl-60um-1um_s": "#1702fa",
    "Ctrl-60um-20um_s": "#07014a",
    "EGTA-10mM-1h-60um-10um_s": "#004f07",
    "EGTA-5mM-30min-60um_s": "#02cf13",
    "EGTA-5mM-30min-60um-10um_s": "#02cf13",
    "PVIgG-45ug-4h-60um-1um_s": "#f702c2",
    "PVIgG-45ug-4h-60um-10um_s": "#940174",
    "PVIgG-100ug-4h-60um-1um_s": "#c603fc",
    "PVIgG-100ug-4h-60um-10um_s": "#6e018c",
    "PVIgG-100ug-4h-60um-20um_s": "#2a0136",
}
EXP_ORDER = tuple(EXP_COLORS)
FALLBACK_EXP_COLOR = "#808080"

DEFAULT_MECHANICAL_FIT_PARAMETERS = [
    "elastic.K0",
    "distribution.non_slacked_K",
    "distribution.non_slacked_eta",
    "distribution.recruited_K",
    "distribution.recruited_eta",
    "distribution.slack_min",
    "distribution.slack_max",
]

DEFAULT_FRACTURE_FIT_PARAMETERS = [
    "fracture.k0",
    "fracture.sigma_c",
]

LOG_PARAMETER_SUFFIXES = (".K", ".eta", ".K0", ".k0", ".sigma_c")
LOG_PARAMETER_NAMES = {
    "distribution.non_slacked_K",
    "distribution.non_slacked_eta",
    "distribution.recruited_K",
    "distribution.recruited_eta",
}

MAXWELL_BRANCH_K_UPPER_BOUND_KPA = 30.0
MAXWELL_BRANCH_ETA_LOWER_BOUND_KPA_S = 1.0e-3
RECRUITED_BRANCH_SIGMA_C_LOWER_BOUND_KPA = 1.0e-3

DEFAULT_BOUNDS: Dict[str, Tuple[float, float]] = {
    "elastic.K0": (1.0e-8, 1.0e4),
    "distribution.non_slacked_K": (1.0e-8, MAXWELL_BRANCH_K_UPPER_BOUND_KPA),
    "distribution.non_slacked_eta": (MAXWELL_BRANCH_ETA_LOWER_BOUND_KPA_S, 1.0e8),
    "distribution.recruited_K": (1.0e-8, MAXWELL_BRANCH_K_UPPER_BOUND_KPA),
    "distribution.recruited_eta": (MAXWELL_BRANCH_ETA_LOWER_BOUND_KPA_S, 1.0e8),
    "distribution.slack_min": (MIN_RECRUITMENT_STRAIN, 2.5),
    "distribution.slack_max": (MIN_RECRUITMENT_STRAIN, 2.5),
    "branches.*.K": (1.0e-8, MAXWELL_BRANCH_K_UPPER_BOUND_KPA),
    "branches.*.eta": (MAXWELL_BRANCH_ETA_LOWER_BOUND_KPA_S, 1.0e8),
    "branches.*.slack_strain": (MIN_RECRUITMENT_STRAIN, 2.5),
    "branches.*.k0": (1.0e-15, 1.0e2),
    "branches.*.sigma_c": (1.0e-4, 1.0e2),
    "fracture.k0": (1.0e-15, 1.0e2),
    "fracture.sigma_c": (1.0e-4, 1.0e2),
}


def optimizer_worker_count() -> int:
    for name in ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS"):
        value = os.environ.get(name)
        if value:
            try:
                workers = int(value)
            except ValueError:
                continue
            if workers > 0:
                return workers
    if hasattr(os, "sched_getaffinity"):
        try:
            affinity_workers = len(os.sched_getaffinity(0))
            if affinity_workers > 0:
                return affinity_workers
        except OSError:
            pass
    return max(os.cpu_count() or 1, 1)


def min_eval_percent_to_fraction(value: float) -> float:
    percent = float(value)
    if not math.isfinite(percent):
        raise ValueError("--min_eval must be finite")
    if percent < 0.0 or percent > 100.0:
        raise ValueError("--min_eval must be between 0 and 100")
    return percent / 100.0


class ProgressBar:
    def __init__(self, label: str, total: int, enabled: bool = True) -> None:
        self.label = label
        self.total = max(int(total), 1)
        self.enabled = enabled
        self.current = 0
        self.started_at = time.time()
        self._last_len = 0

    def update(self, current: int | None = None, step: int = 1, detail: str = "") -> None:
        if not self.enabled:
            return
        if current is None:
            self.current += step
        else:
            self.current = int(current)
        shown = min(max(self.current, 0), self.total)
        fraction = shown / self.total
        width = 30
        filled = int(round(width * fraction))
        bar = "#" * filled + "-" * (width - filled)
        elapsed = max(time.time() - self.started_at, 0.0)
        message = f"\r{self.label}: [{bar}] {self.current}/{self.total} {100.0 * fraction:5.1f}%"
        if detail:
            message += f" | {detail}"
        message += f" | {elapsed:5.1f}s"
        padding = " " * max(self._last_len - len(message), 0)
        try:
            sys.stderr.write(message + padding)
            sys.stderr.flush()
        except (OSError, ValueError):
            pass
        self._last_len = len(message)

    def finish(self, detail: str = "done") -> None:
        if not self.enabled:
            return
        self.update(current=self.total, detail=detail)
        try:
            sys.stderr.write("\n")
            sys.stderr.flush()
        except (OSError, ValueError):
            pass
        self._last_len = 0


class ExperimentTrace:
    def __init__(
        self,
        exp: str,
        sample: str,
        time: np.ndarray,
        strain: np.ndarray,
        stress: np.ndarray,
        strain_rate: float,
        input_processing: Dict[str, object] | None = None,
        metadata: Dict[str, str] | None = None,
    ) -> None:
        self.exp = exp
        self.sample = sample
        self.time = time
        self.strain = strain
        self.stress = stress
        self.strain_rate = strain_rate
        self.input_processing = dict(input_processing or {})
        self.metadata = dict(metadata or {})

    @property
    def trace_id(self) -> str:
        return f"{self.exp}__sample_{self.sample}"


def parse_prescribed_strain_rate(exp_name: str, nucleus_distance_um: float) -> float:
    if not math.isfinite(nucleus_distance_um) or nucleus_distance_um <= 0.0:
        raise ValueError("nucleus_distance_um must be positive")
    match = re.search(
        r"(\d+(?:\.\d+)?)\s*(?:um/s|um_s|um-s|\u00b5m/s|\u00b5m_s|\u03bcm/s|\u03bcm_s)",
        exp_name,
        re.IGNORECASE,
    )
    if match:
        displacement_rate_um_s = float(match.group(1))
    else:
        # Protocol mappings retained from OlderCurveDataAnalysis.parse_experiment_metadata.
        normalized_exp = re.sub(r"\s+", "", exp_name).lower()
        tokens = [token for token in re.split(r"[-_]+", exp_name.strip()) if token]
        legacy_array_protocol = (
            tokens
            and tokens[0].lower() in {"ak23", "control", "ctrl"}
            and re.search(r"(?:^|[-_])R(\d+)(?=$|[-_])", exp_name, re.IGNORECASE)
            and re.search(r"Str([01])", exp_name, re.IGNORECASE)
        )
        if legacy_array_protocol or normalized_exp in {"control_60um_pvigg", "pvigg-60um-45ug-4h"}:
            displacement_rate_um_s = 10.0
        else:
            raise ValueError(f"Could not parse displacement rate from Exp={exp_name!r}")
    if displacement_rate_um_s <= 0.0:
        raise ValueError(f"Displacement rate must be positive for Exp={exp_name!r}")
    return displacement_rate_um_s / nucleus_distance_um


def experiment_stress_divisor(exp_name: str) -> float:
    match = re.search(r"Str([01])", exp_name, re.IGNORECASE)
    return LEGACY_STRESS_DIVISORS[int(match.group(1))] if match else 1.0


CONDITION_FIELDS = ("CellLine", "Treatment", "Dosage", "Duration", "Displacement", "Displacement Rate", "Date")
STRUCTURED_COLUMNS = set(CONDITION_FIELDS) | {"Overall SampleNumber", "Date SampleNumber", "Time", "Strain", "Stress"}
VIDEO_CLASSES = ("1", "2", "3", "4", "5", "N/A")


def positive_sample_number(value: object, label: str, minimum: int = 1) -> int:
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be an integer, got {value!r}") from exc
    if not math.isfinite(number) or not number.is_integer() or number < minimum:
        raise ValueError(f"{label} must be an integer >= {minimum}, got {value!r}")
    return int(number)


def normalize_experiment_date(value: object) -> str:
    if isinstance(value, (date, datetime)):
        return value.strftime("%Y-%m-%d")
    for fmt in ("%m-%d-%y", "%m-%d-%Y", "%Y-%m-%d"):
        try:
            return datetime.strptime(str(value).strip(), fmt).strftime("%Y-%m-%d")
        except ValueError:
            pass
    raise ValueError(f"Unsupported experiment date {value!r}; use MM-DD-YY, MM-DD-YYYY, or YYYY-MM-DD")


def normalize_condition(value: object) -> str:
    text = str(value).strip().lower().replace("\u00b5", "u").replace("\u03bc", "u")
    return re.sub(r"[\s_/]+", "", text)


def prepare_structured_rows(rows: List[Dict[str, str]]) -> Dict[Tuple[str, str], Dict[str, str]]:
    metadata_by_key = {}
    identities = {}
    for row_number, row in enumerate(rows, start=2):
        metadata = {name: str(row.get(name) or "").strip() for name in CONDITION_FIELDS}
        if any(not metadata[name] for name in CONDITION_FIELDS if name not in {"Dosage", "Duration"}):
            raise ValueError(f"CSV row {row_number}: condition metadata other than Dosage/Duration must not be blank")
        normalize_experiment_date(metadata["Date"])
        overall = str(positive_sample_number(row.get("Overall SampleNumber"), "Overall SampleNumber"))
        local = str(positive_sample_number(row.get("Date SampleNumber"), "Date SampleNumber"))
        metadata.update({"Overall SampleNumber": overall, "Date SampleNumber": local})
        exp = " | ".join(metadata[name] for name in CONDITION_FIELDS)
        identity = (exp, local)
        if identity in identities and identities[identity] != overall:
            raise ValueError(f"CSV row {row_number}: one date-specific sample has multiple overall identifiers")
        identities[identity] = overall
        key = (exp, overall)
        if key in metadata_by_key and metadata_by_key[key] != metadata:
            raise ValueError(f"CSV row {row_number}: conflicting metadata for overall sample {overall}")
        metadata_by_key[key] = metadata
        row.update({"Exp": exp, "SampleNumber": overall, "TimeAdjusted": row.get("Time")})
    return metadata_by_key


def read_experiment_csv(
    path: Path,
    nucleus_distance_um: float,
    zero_stress: bool,
    clip_to_peak: bool,
    only_exp: str | None,
    only_sample_number: str | None,
    max_traces: int | None,
    show_progress: bool,
) -> List[ExperimentTrace]:
    print(f"Reading experiment CSV: {path}", file=sys.stderr, flush=True)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fieldnames = set(reader.fieldnames or [])
        required = {"SampleNumber", "TimeAdjusted", "Strain", "Stress", "Exp"}
        structured = STRUCTURED_COLUMNS.issubset(fieldnames)
        if not structured and not required.issubset(fieldnames):
            raise ValueError(
                f"Missing CSV columns. Legacy format needs {sorted(required - fieldnames)}; "
                f"condition-column format needs {sorted(STRUCTURED_COLUMNS - fieldnames)}"
            )
        rows = list(reader)

    metadata_by_key = prepare_structured_rows(rows) if structured else {}

    print(f"Read {len(rows)} CSV rows from {path}", file=sys.stderr)
    grouped: Dict[Tuple[str, str], List[Dict[str, str]]] = {}
    for row in rows:
        key = (row["Exp"], row["SampleNumber"])
        grouped.setdefault(key, []).append(row)
    print(f"Found {len(grouped)} unique (Exp, SampleNumber) trace pairs", file=sys.stderr)

    if only_exp is not None or only_sample_number is not None:
        grouped = {
            key: value
            for key, value in grouped.items()
            if (only_exp is None or key[0] == only_exp)
            and (only_sample_number is None or key[1] == only_sample_number)
        }
        print(f"After trace filters: {len(grouped)} trace pairs", file=sys.stderr)

    if max_traces is not None:
        if max_traces <= 0:
            raise ValueError("max_traces must be positive")
        grouped = dict(list(grouped.items())[:max_traces])
        print(f"After --max-traces {max_traces}: {len(grouped)} trace pairs", file=sys.stderr)

    if not grouped:
        raise ValueError("No traces matched the requested filters")

    traces: List[ExperimentTrace] = []
    duplicate_time_row_count = 0
    clipped_row_count = 0
    skipped_invalid_row_count = 0
    corrected_trace_counts: Dict[float, int] = {}
    progress = ProgressBar("Cleaning traces", len(grouped), show_progress)

    for idx, ((exp, sample), group) in enumerate(grouped.items(), start=1):
        parsed = []
        for row in group:
            try:
                parsed.append(
                    (
                        float(row["TimeAdjusted"]),
                        CSV_STRAIN_SCALE * float(row["Strain"]),
                        float(row["Stress"]),
                    )
                )
            except (TypeError, ValueError):
                skipped_invalid_row_count += 1
                continue

        if len(parsed) < 3:
            progress.update(idx, detail=f"valid traces: {len(traces)} | skipped")
            continue

        arr = np.asarray(parsed, dtype=float)
        finite = np.all(np.isfinite(arr), axis=1)
        skipped_invalid_row_count += int(np.count_nonzero(~finite))
        arr = arr[finite]
        arr = arr[np.argsort(arr[:, 0], kind="mergesort")]
        _, unique_time_indices = np.unique(arr[:, 0], return_index=True)
        duplicate_time_rows = int(arr.shape[0] - unique_time_indices.size)
        duplicate_time_row_count += duplicate_time_rows
        arr = arr[np.sort(unique_time_indices)]

        if arr.shape[0] < 3:
            progress.update(idx, detail=f"valid traces: {len(traces)} | skipped")
            continue

        time = arr[:, 0]
        strain = arr[:, 1]
        stress_divisor = 1.0 if structured else experiment_stress_divisor(exp)
        stress = arr[:, 2] / stress_divisor
        if zero_stress:
            stress = stress - stress[0]

        clipped_rows = 0
        if clip_to_peak:
            peak_idx = int(np.argmax(stress))
            clipped_rows = int(stress.size - (peak_idx + 1))
            time = time[: peak_idx + 1]
            strain = strain[: peak_idx + 1]
            stress = stress[: peak_idx + 1]
            clipped_row_count += clipped_rows

        if stress.size < 3:
            progress.update(idx, detail=f"valid traces: {len(traces)} | skipped")
            continue

        trace = ExperimentTrace(
            exp=exp,
            sample=sample,
            time=time,
            strain=strain,
            stress=stress,
            strain_rate=parse_prescribed_strain_rate(
                metadata_by_key[(exp, sample)]["Displacement Rate"] if structured else exp,
                nucleus_distance_um,
            ),
            input_processing={
                "source_csv": str(path.resolve()),
                "strain_scale": CSV_STRAIN_SCALE,
                "stress_divisor": stress_divisor,
                "stress_zeroed_after_correction": bool(zero_stress),
                "clip_to_peak": bool(clip_to_peak),
                "nucleus_distance_um": float(nucleus_distance_um),
                "schema": "condition_columns" if structured else "legacy_exp",
                "experiment_name_preserved": not structured,
                "condition_metadata": metadata_by_key.get((exp, sample), {}),
                "stress_correction_policy": "already processed stress; no legacy divisor" if structured else "legacy experiment-name divisors",
                "legacy_protocol_source": None if structured else "OlderCurveDataAnalysis.py: parse_experiment_metadata and normalize_stress",
            },
            metadata=metadata_by_key.get((exp, sample)),
        )
        traces.append(trace)
        if stress_divisor != 1.0:
            corrected_trace_counts[stress_divisor] = corrected_trace_counts.get(stress_divisor, 0) + 1
        detail = f"valid traces: {len(traces)} | kept"
        if duplicate_time_rows:
            detail += f" | duplicate times dropped: {duplicate_time_rows}"
        if clipped_rows:
            detail += f" | post-peak rows clipped: {clipped_rows}"
        progress.update(idx, detail=detail)

    progress.finish(detail=f"{len(traces)} valid traces")
    if skipped_invalid_row_count:
        print(f"Skipped {skipped_invalid_row_count} rows with missing, non-numeric, or non-finite measurements", file=sys.stderr)
    for divisor, count in sorted(corrected_trace_counts.items()):
        print(f"Applied legacy stress divisor {divisor:g} to {count} trace(s) before baseline subtraction", file=sys.stderr)
    if duplicate_time_row_count:
        print(f"Dropped {duplicate_time_row_count} duplicate TimeAdjusted rows", file=sys.stderr)
    if clipped_row_count:
        print(f"Clipped {clipped_row_count} post-peak rows", file=sys.stderr)
    if not traces:
        raise ValueError("No valid traces found in CSV")
    return traces


def read_shared_bytes(path: Path) -> bytes:
    try:
        return path.read_bytes()
    except PermissionError:
        if os.name != "nt":
            raise
    # Excel permits shared readers even when a normal Python open is denied.
    import ctypes
    from ctypes import wintypes
    import msvcrt

    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    create = kernel.CreateFileW
    create.argtypes = (wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, ctypes.c_void_p,
                       wintypes.DWORD, wintypes.DWORD, wintypes.HANDLE)
    create.restype = wintypes.HANDLE
    handle = create(str(path.resolve()), 0x80000000, 0x1 | 0x2 | 0x4, None, 3, 0x80, None)
    if handle == ctypes.c_void_p(-1).value:
        raise ctypes.WinError(ctypes.get_last_error())
    try:
        descriptor = msvcrt.open_osfhandle(handle, os.O_RDONLY | os.O_BINARY)
    except Exception:
        close = kernel.CloseHandle
        close.argtypes = (wintypes.HANDLE,)
        close(handle)
        raise
    with os.fdopen(descriptor, "rb") as stream:
        return stream.read()


def parse_filter_sheet_title(title: str) -> Dict[str, str]:
    tokens = title.split()
    if len(tokens) < 2:
        raise ValueError(f"Workbook sheet {title!r}: expected date followed by treatment")
    metadata = {"Date": normalize_experiment_date(tokens[0]), "Treatment": tokens[1]}
    for token in tokens[2:]:
        normalized = normalize_condition(token)
        if re.fullmatch(r"\d+(?:\.\d+)?um(?:s|-s)", normalized):
            field = "Displacement Rate"
        elif re.fullmatch(r"\d+(?:\.\d+)?um", normalized):
            field = "Displacement"
        elif re.fullmatch(r"\d+(?:\.\d+)?(?:h|min|s|d)", normalized):
            field = "Duration"
        elif re.fullmatch(r"\d+(?:\.\d+)?(?:ugml|ngml|mgml|mm|um)", normalized):
            field = "Dosage"
        else:
            raise ValueError(f"Workbook sheet {title!r}: unsupported metadata token {token!r}")
        if field in metadata:
            raise ValueError(f"Workbook sheet {title!r}: repeated {field}")
        metadata[field] = token
    return metadata


def read_video_filter(path: Path) -> Tuple[List[Dict[str, object]], Dict[str, object]]:
    try:
        import openpyxl
    except ImportError as exc:
        raise ValueError("Workbook filtering needs openpyxl; see the installation section in how to use.md") from exc
    data = read_shared_bytes(path)
    records = []
    workbook = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    try:
        for sheet in workbook:
            metadata = parse_filter_sheet_title(sheet.title)
            rows = sheet.iter_rows(values_only=True)
            headers = [str(value or "").strip() for value in next(rows, ())]
            required = ("Video Number", "Classification", "Rupture?")
            if any(headers.count(name) != 1 for name in required):
                raise ValueError(f"Workbook sheet {sheet.title!r}: needs unique columns {required}")
            indices = [headers.index(name) for name in required]
            for row_number, row in enumerate(rows, start=2):
                if all(value is None for value in row):
                    continue
                values = [row[index] if index < len(row) else None for index in indices]
                location = f"{sheet.title}!{row_number}"
                video = positive_sample_number(values[0], f"{location} Video Number", minimum=0)
                classification = values[1]
                if classification is not None:
                    text = str(classification).strip()
                    if text.upper() == "N/A":
                        classification = "N/A"
                    else:
                        try:
                            classification = str(positive_sample_number(text, f"{location} Classification"))
                        except ValueError as exc:
                            raise ValueError(f"{location}: classification must be 1-5, N/A, or blank") from exc
                        if classification not in VIDEO_CLASSES:
                            raise ValueError(f"{location}: classification must be 1-5 or N/A")
                rupture = values[2]
                if rupture is not None and not isinstance(rupture, bool):
                    text = str(rupture).strip().lower()
                    if text not in {"true", "false", "yes", "no", "1", "0"}:
                        raise ValueError(f"{location}: unrecognized Rupture? value {rupture!r}")
                    rupture = text in {"true", "yes", "1"}
                records.append({"sheet": sheet.title, "row": row_number, "video": video,
                                "classification": classification, "ruptured": rupture, "metadata": metadata})
    finally:
        workbook.close()
    if not records:
        raise ValueError("The workbook has no video records")
    return records, {"path": str(path.resolve()), "sha256": hashlib.sha256(data).hexdigest(),
                     "records": len(records), "saved_values_only": True}


def condition_options(traces: Sequence[ExperimentTrace]) -> Dict[str, List[str]]:
    fields = list(CONDITION_FIELDS)
    if any(not trace.metadata for trace in traces):
        fields.append("Experiment")
    return {field: sorted({trace.exp if field == "Experiment" else trace.metadata.get(field, "Unspecified")
                           for trace in traces}) for field in fields}


def select_experiment_traces(
    traces: Sequence[ExperimentTrace],
    conditions: Dict[str, Sequence[str]] | None = None,
    filtering: bool = False,
    records: Sequence[Dict[str, object]] | None = None,
    classifications: Sequence[str] = ("1",),
    ruptured: bool = True,
) -> Tuple[List[ExperimentTrace], List[Dict[str, object]]]:
    if filtering and records is None:
        raise ValueError("Choose a video-filter workbook, or turn video filtering off")
    selected, audit = [], []
    used_records = {}
    output_keys = set()
    for trace in traces:
        key = (safe_name(trace.exp), safe_name(str(trace.sample)))
        if key in output_keys:
            raise ValueError(f"Duplicate output identity {trace.trace_id}; do not load the same curve twice")
        output_keys.add(key)
        entry = {"trace_id": trace.trace_id, "source_csv": trace.input_processing.get("source_csv", ""),
                 **trace.metadata, "included": False, "reason": "", "sheet": "", "row": "",
                 "video": "", "classification": "", "ruptured": ""}
        if any((trace.exp if field == "Experiment" else trace.metadata.get(field, "Unspecified")) not in values
               for field, values in (conditions or {}).items()):
            entry["reason"] = "condition_not_selected"
        elif filtering:
            if not trace.metadata:
                raise ValueError("Video filtering requires condition-column CSV metadata, including Date SampleNumber")
            video = positive_sample_number(trace.metadata["Date SampleNumber"], "Date SampleNumber") - 1
            matches = []
            for record_index, record in enumerate(records):
                if record["video"] != video:
                    continue
                match = all(
                    (normalize_experiment_date(trace.metadata[field]) == value if field == "Date"
                     else normalize_condition(trace.metadata.get(field, "")) == normalize_condition(value))
                    for field, value in record["metadata"].items()
                )
                if match:
                    matches.append((record_index, record))
            if len(matches) > 1:
                raise ValueError(f"Ambiguous workbook match for {trace.trace_id}: "
                                 + ", ".join(f"{r['sheet']}!{r['row']}" for _, r in matches))
            if not matches:
                entry["reason"] = "no_workbook_match"
            else:
                record_index, record = matches[0]
                if record_index in used_records:
                    raise ValueError(f"Workbook row {record['sheet']}!{record['row']} matches multiple curves; "
                                     "select a single condition or supply unambiguous workbook metadata")
                used_records[record_index] = trace.trace_id
                entry.update({name: record[name] for name in ("sheet", "row", "video", "classification", "ruptured")})
                if record["ruptured"] is not True:
                    entry["reason"] = "not_ruptured" if record["ruptured"] is False else "rupture_unknown"
                elif not ruptured:
                    entry["reason"] = "ruptured_not_selected"
                elif record["classification"] not in classifications:
                    entry["reason"] = "classification_not_selected"
        if not entry["reason"]:
            entry.update({"included": True, "reason": "included"})
            selected.append(trace)
        audit.append(entry)
    return selected, audit


def choose_experiment_traces(traces: List[ExperimentTrace], read_more) -> Tuple[List[ExperimentTrace], Dict[str, object], List[Dict[str, object]]]:
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk

    root = tk.Tk()
    root.title("Choose experiments")
    root.geometry("1000x720")
    root.minsize(720, 520)
    root.columnconfigure(0, weight=1)
    root.rowconfigure(0, weight=1)
    frame = ttk.Frame(root, padding=12)
    frame.grid(sticky="nsew")
    frame.columnconfigure(0, weight=1)
    frame.rowconfigure(1, weight=1)
    frame.rowconfigure(4, weight=2)
    toolbar = ttk.Frame(frame)
    toolbar.grid(row=0, column=0, sticky="ew", pady=(0, 8))
    notebook = ttk.Notebook(frame)
    notebook.grid(row=1, column=0, sticky="nsew")
    enabled = tk.BooleanVar(root, value=False)
    class_vars = {value: tk.BooleanVar(root, value=value == "1") for value in VIDEO_CLASSES}
    rupture_var = tk.BooleanVar(root, value=True)
    workbook_label = tk.StringVar(root, value="No workbook selected")
    status = tk.StringVar(root)
    variables = {}
    records, workbook_info, result = None, None, None
    filter_widgets = []
    options_frame = ttk.Frame(frame)
    options_frame.grid(row=2, column=0, sticky="ew", pady=10)
    ttk.Checkbutton(options_frame, text="Filter using video workbook", variable=enabled,
                    command=lambda: toggle_filter()).grid(row=0, column=0, sticky="w")
    browse = ttk.Button(options_frame, text="Choose workbook", command=lambda: load_workbook())
    browse.grid(row=0, column=1, padx=10)
    filter_widgets.append(browse)
    workbook_text = ttk.Label(options_frame, textvariable=workbook_label, wraplength=650)
    workbook_text.grid(row=1, column=0, columnspan=3, sticky="w", pady=4)
    classes_frame = ttk.Frame(options_frame)
    classes_frame.grid(row=2, column=0, columnspan=3, sticky="w")
    ttk.Label(classes_frame, text="Classification:").pack(side="left", padx=(0, 8))
    for value, variable in class_vars.items():
        control = ttk.Checkbutton(classes_frame, text=value, variable=variable, command=lambda: refresh())
        control.pack(side="left", padx=6)
        filter_widgets.append(control)
    rupture_box = ttk.Checkbutton(classes_frame, text="Ruptured videos", variable=rupture_var, command=lambda: refresh())
    rupture_box.pack(side="left", padx=16)
    filter_widgets.append(rupture_box)
    status_text = ttk.Label(frame, textvariable=status, wraplength=930)
    status_text.grid(row=3, column=0, sticky="w", pady=(0, 8))
    frame.bind("<Configure>", lambda event: (
        status_text.configure(wraplength=max(300, event.width - 24)),
        workbook_text.configure(wraplength=max(300, event.width - 24)),
    ))
    preview_frame = ttk.Frame(frame)
    preview_frame.grid(row=4, column=0, sticky="nsew")
    preview_frame.columnconfigure(0, weight=1)
    preview_frame.rowconfigure(0, weight=1)
    preview = ttk.Treeview(preview_frame, columns=("sample", "condition", "decision"), show="headings", height=10)
    for name, label, width in (("sample", "Sample", 70), ("condition", "Experiment", 580), ("decision", "Selection", 190)):
        preview.heading(name, text=label)
        preview.column(name, width=width, minwidth=50)
    preview.grid(row=0, column=0, sticky="nsew")
    scrollbar = ttk.Scrollbar(preview_frame, orient="vertical", command=preview.yview)
    scrollbar.grid(row=0, column=1, sticky="ns")
    preview.configure(yscrollcommand=scrollbar.set)
    horizontal = ttk.Scrollbar(preview_frame, orient="horizontal", command=preview.xview)
    horizontal.grid(row=1, column=0, sticky="ew")
    preview.configure(xscrollcommand=horizontal.set)
    actions = ttk.Frame(frame)
    actions.grid(row=5, column=0, sticky="e", pady=(12, 0))

    def choices():
        return {field: [value for value, variable in values.items() if variable.get()]
                for field, values in variables.items()}

    def refresh():
        preview.delete(*preview.get_children())
        try:
            selected, audit = select_experiment_traces(traces, choices(), enabled.get(), records,
                                                      [v for v, var in class_vars.items() if var.get()], rupture_var.get())
        except ValueError as exc:
            status.set(str(exc))
            run_button.state(["disabled"])
            return
        status.set(f"{len(selected)} of {len(traces)} curves selected")
        run_button.state(["!disabled"] if selected else ["disabled"])
        for trace, entry in zip(traces, audit):
            preview.insert("", "end", values=(trace.sample, trace.exp, str(entry["reason"]).replace("_", " ")))

    def rebuild_conditions():
        previous = {field: {value: var.get() for value, var in values.items()} for field, values in variables.items()}
        for tab in notebook.tabs():
            notebook.nametowidget(tab).destroy()
        variables.clear()
        for field, values in condition_options(traces).items():
            page = ttk.Frame(notebook)
            notebook.add(page, text=field)
            canvas = tk.Canvas(page, highlightthickness=0)
            scroll = ttk.Scrollbar(page, orient="vertical", command=canvas.yview)
            scroll.pack(side="right", fill="y")
            canvas.pack(side="left", fill="both", expand=True)
            canvas.configure(yscrollcommand=scroll.set)
            interior = ttk.Frame(canvas)
            window = canvas.create_window((0, 0), window=interior, anchor="nw")
            interior.bind("<Configure>", lambda event, c=canvas: c.configure(scrollregion=c.bbox("all")))
            canvas.bind("<Configure>", lambda event, c=canvas, w=window: c.itemconfigure(w, width=event.width))
            variables[field] = {}
            for value in values:
                variable = tk.BooleanVar(root, value=previous.get(field, {}).get(value, True))
                variables[field][value] = variable
                ttk.Checkbutton(interior, text=value or "Not specified", variable=variable, command=refresh).pack(anchor="w", padx=8, pady=3)
        refresh()

    def add_csv():
        paths = filedialog.askopenfilenames(parent=root, title="Add experiment CSV files", filetypes=[("CSV files", "*.csv")])
        if not paths:
            return
        try:
            additions = [trace for path in paths for trace in read_more(Path(path))]
            select_experiment_traces(traces + additions)
        except (ValueError, OSError) as exc:
            messagebox.showerror("Cannot add data", str(exc), parent=root)
            return
        traces.extend(additions)
        rebuild_conditions()

    def load_workbook():
        nonlocal records, workbook_info
        path = filedialog.askopenfilename(parent=root, title="Choose video-filter workbook", filetypes=[("Excel workbook", "*.xlsx")])
        if path:
            try:
                new_records, new_info = read_video_filter(Path(path))
            except Exception as exc:
                messagebox.showerror("Cannot read workbook", str(exc), parent=root)
            else:
                records, workbook_info = new_records, new_info
                workbook_label.set(str(path))
        refresh()

    def toggle_filter():
        for control in filter_widgets:
            control.state(["!disabled"] if enabled.get() else ["disabled"])
        if enabled.get() and records is None:
            load_workbook()
        else:
            refresh()

    def accept():
        nonlocal result
        try:
            selected, audit = select_experiment_traces(traces, choices(), enabled.get(), records,
                                                      [v for v, var in class_vars.items() if var.get()], rupture_var.get())
            if not selected:
                raise ValueError("No curves selected")
        except ValueError as exc:
            messagebox.showerror("Cannot start fitting", str(exc), parent=root)
            return
        result = (selected, {"mode": "gui", "conditions": choices(), "video_filter_enabled": enabled.get(),
                             "classifications": [v for v, var in class_vars.items() if var.get()],
                             "ruptured_selected": rupture_var.get(), "nonruptured_excluded_when_filtering": True,
                             "workbook": workbook_info if enabled.get() else None}, audit)
        root.destroy()

    ttk.Button(toolbar, text="Add CSV files", command=add_csv).pack(side="left")
    ttk.Button(actions, text="Cancel", command=root.destroy).pack(side="left", padx=8)
    run_button = ttk.Button(actions, text="Fit selected curves", command=accept)
    run_button.pack(side="left")
    for control in filter_widgets:
        control.state(["disabled"])
    try:
        rebuild_conditions()
        root.mainloop()
    finally:
        try:
            root.destroy()
        except tk.TclError:
            pass
    if result is None:
        raise SystemExit("Experiment selection cancelled; fitting has not started")
    return result


def json_record_values(value):
    if isinstance(value, dict):
        return {str(key): json_record_values(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [json_record_values(item) for item in value]
    if isinstance(value, np.generic):
        return json_record_values(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, Path):
        return str(value)
    return value


def write_json_record(path: Path, record: Dict[str, object]) -> None:
    contents = json.dumps(json_record_values(record), indent=2, allow_nan=False) + "\n"
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix="." + path.name + ".", suffix=".tmp", delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(contents)
        for attempt in range(6):
            try:
                os.replace(temporary, path)
                break
            except PermissionError:
                if attempt == 5:
                    raise
                time.sleep(.05 * (2 ** attempt))
    finally:
        if temporary is not None:
            try:
                temporary.unlink(missing_ok=True)
            except OSError:
                pass


def write_fit_record(path: Path, record: Dict[str, object], params: ModelParameters | None = None) -> None:
    if record.get("accepted") is True and params is None:
        raise ValueError("An accepted fit record requires model parameters")
    payload = asdict(params) if params is not None else {}
    # Undefined diagnostics become null; non-finite model parameters must not.
    json.dumps(payload, allow_nan=False)
    payload["fit_result"] = record
    write_json_record(path, payload)


def write_selection_audit(output_dir: Path, selection: Dict[str, object], audit: List[Dict[str, object]], traces: Sequence[ExperimentTrace]) -> Dict[str, object]:
    fields = list(dict.fromkeys(key for entry in audit for key in entry))
    run_record = {"selection": selection, "selection_audit": audit, "status": "running", "fits": []}
    write_json_record(output_dir / "run.json", run_record)
    with (output_dir / "selection_audit.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(audit)
    included = {entry["trace_id"]: entry for entry in audit if entry["included"]}
    for trace in traces:
        trace.input_processing["selection"] = {"settings": selection, "decision": included[trace.trace_id]}
    return run_record


def normalize_parameter_name(name: str) -> str:
    if name == "fracture.f_c":
        return "fracture.sigma_c"
    return name


def split_path(name: str) -> List[str]:
    return normalize_parameter_name(name).split(".")


def get_nested(obj: object, name: str) -> float:
    name = normalize_parameter_name(name)
    if name.startswith("distribution."):
        return float(distribution_from_params(obj)[name.removeprefix("distribution.")])
    current = obj
    for part in split_path(name):
        if isinstance(current, list):
            current = current[int(part)]
        else:
            current = getattr(current, part)
    return float(current)


def set_nested(obj: object, name: str, value: float) -> None:
    name = normalize_parameter_name(name)
    if name.startswith("distribution."):
        raise ValueError("distribution parameters are applied together by make_params")
    parts = split_path(name)
    current = obj
    for part in parts[:-1]:
        if isinstance(current, list):
            current = current[int(part)]
        else:
            current = getattr(current, part)
    final = parts[-1]
    if isinstance(current, list):
        current[int(final)] = value
    else:
        setattr(current, final, value)


def bound_key(name: str) -> str:
    name = normalize_parameter_name(name)
    if name.startswith("distribution."):
        return name
    if name.startswith("branches."):
        parts = split_path(name)
        return f"branches.*.{parts[-1]}"
    return name


def is_log_parameter(name: str) -> bool:
    name = normalize_parameter_name(name)
    return name in LOG_PARAMETER_NAMES or name.endswith(LOG_PARAMETER_SUFFIXES)


def encode_value(name: str, value: float) -> float:
    if is_log_parameter(name):
        return math.log(max(value, 1.0e-300))
    return value


def decode_value(name: str, value: float) -> float:
    if is_log_parameter(name):
        return math.exp(value)
    return value


def encoded_bounds(name: str) -> Tuple[float, float]:
    key = bound_key(name)
    if key not in DEFAULT_BOUNDS:
        raise ValueError(f"No default bounds are defined for {name!r}")
    lo, hi = DEFAULT_BOUNDS[key]
    return encode_value(name, lo), encode_value(name, hi)


def is_stiffness_parameter(name: str) -> bool:
    normalized = normalize_parameter_name(name)
    return normalized == "elastic.K0" or normalized.endswith(".K")


def is_maxwell_viscosity_parameter(name: str) -> bool:
    normalized = normalize_parameter_name(name)
    return normalized in {
        "distribution.non_slacked_eta",
        "distribution.recruited_eta",
    } or (normalized.startswith("branches.") and normalized.endswith(".eta"))


def branch_index_from_parameter_name(name: str) -> int | None:
    normalized = normalize_parameter_name(name)
    parts = normalized.split(".")
    if len(parts) >= 3 and parts[0] == "branches":
        try:
            return int(parts[1])
        except ValueError:
            return None
    return None


def positive_slope_stiffness_cap(trace: ExperimentTrace) -> float | None:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size < 2:
        return None

    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    stress = stress[unique]
    if strain.size < 2:
        return None

    d_strain = np.diff(strain)
    d_stress = np.diff(stress)
    valid = d_strain > 1.0e-12
    slopes = d_stress[valid] / d_strain[valid]
    positive = slopes[np.isfinite(slopes) & (slopes > 0.0)]
    if positive.size == 0:
        return None

    slope_scale = float(np.nanpercentile(positive, STIFFNESS_CAP_POSITIVE_SLOPE_PERCENTILE))
    if not math.isfinite(slope_scale) or slope_scale <= 0.0:
        return None
    return max(STIFFNESS_CAP_FACTOR * slope_scale, DEFAULT_BOUNDS["elastic.K0"][0])


def l_window_positive_slope_stiffness_cap(trace: ExperimentTrace, l_value: int | None) -> float | None:
    if l_value is None:
        return positive_slope_stiffness_cap(trace)

    l_value = int(l_value)
    if l_value <= 0:
        return positive_slope_stiffness_cap(trace)

    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size < l_value + 1:
        return positive_slope_stiffness_cap(trace)

    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    stress = stress[unique]
    if strain.size < l_value + 1:
        return positive_slope_stiffness_cap(trace)

    starts = np.arange(0, strain.size - l_value)
    d_strain = strain[starts + l_value] - strain[starts]
    valid = d_strain > 1.0e-12
    slopes = (stress[starts + l_value] - stress[starts]) / np.maximum(d_strain, 1.0e-300)
    positive = slopes[np.isfinite(slopes) & valid & (slopes > 0.0)]
    if positive.size == 0:
        return positive_slope_stiffness_cap(trace)

    slope_scale = float(np.nanpercentile(positive, STIFFNESS_CAP_POSITIVE_SLOPE_PERCENTILE))
    if not math.isfinite(slope_scale) or slope_scale <= 0.0:
        return positive_slope_stiffness_cap(trace)
    return max(STIFFNESS_CAP_FACTOR * slope_scale, DEFAULT_BOUNDS["elastic.K0"][0])


def experimental_peak_stress(trace: ExperimentTrace) -> float | None:
    stress = np.asarray(trace.stress, dtype=float)
    stress = stress[np.isfinite(stress)]
    if stress.size == 0:
        return None
    peak_stress = float(np.nanmax(stress))
    if not math.isfinite(peak_stress) or peak_stress <= 0.0:
        return None
    return peak_stress


def is_early_break_sigma_c_parameter(name: str, base_params: ModelParameters | None = None) -> bool:
    normalized = normalize_parameter_name(name)
    if normalized == "fracture.sigma_c":
        return True
    branch_index = branch_index_from_parameter_name(normalized)
    if not normalized.endswith(".sigma_c") or branch_index is None:
        return False
    if base_params is None:
        return branch_index == 0
    return branch_index < len(base_params.branches) and base_params.branches[branch_index].slack_strain <= 0.0


def is_recruited_branch_sigma_c_parameter(name: str, base_params: ModelParameters | None = None) -> bool:
    normalized = normalize_parameter_name(name)
    if not (normalized.startswith("branches.") and normalized.endswith(".sigma_c")):
        return False
    branch_index = branch_index_from_parameter_name(normalized)
    if branch_index is None:
        return False
    if base_params is None:
        return branch_index >= 1
    return branch_index < len(base_params.branches) and base_params.branches[branch_index].slack_strain > 0.0


def maxwell_k_upper_for_eta_name(name: str, stiffness_cap: float | None) -> float | None:
    normalized = normalize_parameter_name(name)
    if normalized == "distribution.non_slacked_eta":
        k_key = "distribution.non_slacked_K"
    elif normalized == "distribution.recruited_eta":
        k_key = "distribution.recruited_K"
    elif normalized.startswith("branches.") and normalized.endswith(".eta"):
        k_key = "branches.*.K"
    else:
        return None

    k_upper = float(DEFAULT_BOUNDS[k_key][1])
    if stiffness_cap is not None and math.isfinite(float(stiffness_cap)) and float(stiffness_cap) > 0.0:
        k_upper = min(k_upper, float(stiffness_cap))
    return max(k_upper, float(DEFAULT_BOUNDS[k_key][0]))


def recruitment_strain_for_eta_name(name: str, base_params: ModelParameters | None) -> float:
    normalized = normalize_parameter_name(name)
    if normalized == "distribution.non_slacked_eta":
        return 0.0

    if base_params is None or not base_params.branches:
        return 0.0

    if normalized == "distribution.recruited_eta":
        recruited = [branch for branch in base_params.branches if branch.slack_strain > 0.0]
        if not recruited:
            return 0.0
        return min(max(float(branch.slack_strain), 0.0) for branch in recruited)

    branch_index = branch_index_from_parameter_name(normalized)
    if branch_index is None or branch_index < 0 or branch_index >= len(base_params.branches):
        return 0.0
    return max(float(base_params.branches[branch_index].slack_strain), 0.0)


def eta_upper_from_active_time(
    name: str,
    trace: ExperimentTrace,
    base_params: ModelParameters | None,
    d_eps: float,
    stiffness_cap: float | None,
) -> float | None:
    k_upper = maxwell_k_upper_for_eta_name(name, stiffness_cap)
    if k_upper is None:
        return None

    stress = np.asarray(trace.stress, dtype=float)
    strain = np.asarray(trace.strain, dtype=float)
    finite = np.isfinite(stress) & np.isfinite(strain)
    if not np.any(finite):
        return None

    finite_strain = strain[finite]
    finite_stress = stress[finite]
    peak_strain = float(finite_strain[int(np.nanargmax(finite_stress))])
    rate = max(abs(float(trace.strain_rate)), 1.0e-12)
    min_time_step = experimental_time_step(trace, d_eps)
    recruitment_strain = recruitment_strain_for_eta_name(name, base_params)
    active_time = max((peak_strain - recruitment_strain) / rate, min_time_step)
    return max(
        MAXWELL_BRANCH_ETA_LOWER_BOUND_KPA_S,
        ACTIVE_TAU_TIME_FACTOR * k_upper * active_time,
    )


def fit_bounds(
    names: Sequence[str],
    trace: ExperimentTrace,
    base_params: ModelParameters | None = None,
    d_eps: float = 0.002,
) -> np.ndarray:
    bounds = np.asarray([encoded_bounds(name) for name in names], dtype=float)
    stiffness_cap = positive_slope_stiffness_cap(trace)
    early_sigma_c_upper = experimental_peak_stress(trace)

    for index, name in enumerate(names):
        if is_stiffness_parameter(name) and stiffness_cap is not None:
            capped_upper = encode_value(name, stiffness_cap)
            bounds[index, 1] = min(bounds[index, 1], capped_upper)

        if is_early_break_sigma_c_parameter(name, base_params) and early_sigma_c_upper is not None:
            bounded_upper = max(float(early_sigma_c_upper), DEFAULT_BOUNDS[bound_key(name)][0])
            bounds[index, 1] = min(bounds[index, 1], encode_value(name, bounded_upper))

        if is_recruited_branch_sigma_c_parameter(name, base_params):
            sigma_c_lower = RECRUITED_BRANCH_SIGMA_C_LOWER_BOUND_KPA
            bounds[index, 0] = max(bounds[index, 0], encode_value(name, sigma_c_lower))
            if early_sigma_c_upper is not None:
                bounded_upper = max(float(early_sigma_c_upper), sigma_c_lower)
                bounds[index, 1] = min(bounds[index, 1], encode_value(name, bounded_upper))

        if is_maxwell_viscosity_parameter(name):
            eta_upper = eta_upper_from_active_time(name, trace, base_params, d_eps, stiffness_cap)
            if eta_upper is not None:
                bounds[index, 1] = min(bounds[index, 1], encode_value(name, eta_upper))

        bounds[index, 0] = min(bounds[index, 0], bounds[index, 1])
    return bounds


def distribution_from_params(params: ModelParameters) -> Dict[str, float]:
    non_slacked = [branch for branch in params.branches if branch.slack_strain <= 0.0]
    recruited = [branch for branch in params.branches if branch.slack_strain > 0.0]
    return {
        "non_slacked_K": float(np.mean([branch.K for branch in non_slacked])) if non_slacked else 6.0,
        "non_slacked_eta": float(np.mean([branch.eta for branch in non_slacked])) if non_slacked else 20.0,
        "recruited_K": float(np.mean([branch.K for branch in recruited])) if recruited else 30.0,
        "recruited_eta": float(np.mean([branch.eta for branch in recruited])) if recruited else 30.0,
        "slack_min": float(min(branch.slack_strain for branch in recruited)) if recruited else 0.5,
        "slack_max": float(max(branch.slack_strain for branch in recruited)) if recruited else 1.5,
    }


def make_params(
    base: ModelParameters,
    names: Sequence[str],
    encoded_values: Sequence[float],
    recruited_branch_count: int,
) -> ModelParameters:
    params = copy.deepcopy(base)
    distribution = distribution_from_params(params)
    for name, encoded in zip(names, encoded_values):
        name = normalize_parameter_name(name)
        value = decode_value(name, float(encoded))
        if name.startswith("distribution."):
            distribution[name.removeprefix("distribution.")] = value
        else:
            set_nested(params, name, value)

    if any(name.startswith("distribution.") for name in names):
        normalized_names = {normalize_parameter_name(name) for name in names}
        non_slacked_branches = [branch for branch in params.branches if branch.slack_strain <= 0.0]
        non_slacked_branch = non_slacked_branches[0] if non_slacked_branches else None
        recruited_branches = [branch for branch in params.branches if branch.slack_strain > 0.0]
        non_slacked_k0 = (
            float(non_slacked_branch.k0)
            if non_slacked_branch is not None
            else float(params.fracture.k0)
        )
        non_slacked_sigma_c = (
            float(non_slacked_branch.sigma_c)
            if non_slacked_branch is not None
            else float(params.fracture.sigma_c)
        )
        if recruited_branches:
            recruited_k0 = float(np.mean([branch.k0 for branch in recruited_branches]))
            recruited_sigma_c = float(np.mean([branch.sigma_c for branch in recruited_branches]))
        else:
            recruited_k0 = float(params.fracture.k0)
            recruited_sigma_c = float(params.fracture.sigma_c)
        slack_min_raw = max(float(distribution["slack_min"]), MIN_RECRUITMENT_STRAIN)
        slack_max_raw = max(float(distribution["slack_max"]), MIN_RECRUITMENT_STRAIN)
        slack_min = min(slack_min_raw, slack_max_raw)
        slack_max = max(slack_min_raw, slack_max_raw)
        if slack_max <= slack_min:
            slack_max = slack_min + 1.0e-6
        if {"distribution.slack_min", "distribution.slack_max"}.intersection(normalized_names):
            params.branches = make_duque_style_branches(
                recruited_branch_count=recruited_branch_count,
                non_slacked_K=distribution["non_slacked_K"],
                non_slacked_eta=distribution["non_slacked_eta"],
                recruited_K=distribution["recruited_K"],
                recruited_eta=distribution["recruited_eta"],
                slack_min=slack_min,
                slack_max=slack_max,
                non_slacked_k0=non_slacked_k0,
                non_slacked_sigma_c=non_slacked_sigma_c,
                recruited_k0=recruited_k0,
                recruited_sigma_c=recruited_sigma_c,
            )
        else:
            for branch in params.branches:
                group = "non_slacked" if branch.slack_strain <= 0.0 else "recruited"
                branch.K = distribution[f"{group}_K"]
                branch.eta = distribution[f"{group}_eta"]
    return params


def validate_fit_names(base: ModelParameters, names: Sequence[str]) -> None:
    if "fracture.chi" in names:
        raise ValueError("fracture.chi is not fitted in this parallel, imposed-strain path model")
    if "fracture.f_star" in names:
        raise ValueError("fracture.f_star is not used in the stress-based binary-branch model")
    for name in names:
        name = normalize_parameter_name(name)
        get_nested(base, name)
        encoded_bounds(name)
    if "branches.0.slack_strain" in names:
        raise ValueError("branches.0.slack_strain is fixed at 0.0 for the non-slacked first branch")


def finite_events(values: np.ndarray) -> np.ndarray:
    events = np.asarray(values, dtype=float)
    return events[np.isfinite(events)]


def failure_check_eps_max(trace: ExperimentTrace, d_eps: float) -> float:
    peak_strain = max(float(np.nanmax(trace.strain)), d_eps)
    return peak_strain + max(FULL_FAILURE_WINDOW_FRACTION * peak_strain, 5.0 * d_eps)


def complete_failure_strain(sim) -> float:
    return float(sim.summary.get("failure_strain", math.nan))


def total_branch_break_count(sim) -> tuple[int, int]:
    maxwell_breaks = int(np.count_nonzero(np.isfinite(sim.branch_break)))
    spring_break = 1 if math.isfinite(float(sim.spring_break)) else 0
    total_branches = 1 + int(np.asarray(sim.branch_break).size)
    return spring_break + maxwell_breaks, max(total_branches, 1)


def near_complete_branch_failure_accepted(metrics: Dict[str, float]) -> bool:
    spring_broken = int(metrics["spring_branch_broken"]) >= 1
    maxwell_count = int(metrics["maxwell_branch_count"])
    maxwell_broken = int(metrics["maxwell_branch_break_count"])
    maxwell_unbroken = max(0, maxwell_count - maxwell_broken)
    return spring_broken and maxwell_unbroken <= ACCEPTED_UNBROKEN_MAXWELL_BRANCHES


def near_complete_branch_failure_sim(sim) -> bool:
    spring_broken = math.isfinite(float(getattr(sim, "spring_break", math.nan)))
    branch_break = np.asarray(getattr(sim, "branch_break", []), dtype=float)
    maxwell_count = int(branch_break.size)
    maxwell_broken = int(np.count_nonzero(np.isfinite(branch_break)))
    maxwell_unbroken = max(0, maxwell_count - maxwell_broken)
    return spring_broken and maxwell_unbroken <= ACCEPTED_UNBROKEN_MAXWELL_BRANCHES


def stress_before_complete_failure(sim) -> float:
    failure_strain = complete_failure_strain(sim)
    if not math.isfinite(failure_strain):
        return math.nan
    strain = np.asarray(sim.strain, dtype=float)
    stress = np.asarray(sim.stress, dtype=float)
    before_failure = np.isfinite(strain) & np.isfinite(stress) & (strain < failure_strain)
    if np.any(before_failure):
        return float(np.nanmax(stress[before_failure]))
    return math.nan


def stress_immediately_before_strain(sim, event_strain: float) -> float:
    if not math.isfinite(float(event_strain)):
        return math.nan
    strain = np.asarray(sim.strain, dtype=float)
    stress = np.asarray(sim.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress) & (strain < float(event_strain))
    if not np.any(finite):
        return math.nan
    indices = np.flatnonzero(finite)
    return float(stress[indices[-1]])


def effective_failure_residual_point(sim) -> tuple[float, float]:
    failure_strain = complete_failure_strain(sim)
    if math.isfinite(failure_strain):
        return failure_strain, stress_before_complete_failure(sim)

    if not near_complete_branch_failure_sim(sim):
        return math.nan, math.nan

    events = all_break_events(sim)
    if events.size == 0:
        return math.nan, math.nan

    effective_strain = float(np.nanmax(events))
    return effective_strain, stress_immediately_before_strain(sim, effective_strain)


def r_squared(exp_stress: np.ndarray, sim_stress: np.ndarray) -> float:
    exp = np.asarray(exp_stress, dtype=float)
    sim = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(exp) & np.isfinite(sim)
    exp = exp[finite]
    sim = sim[finite]
    if exp.size < 2:
        return math.nan
    residual_sum = float(np.sum((exp - sim) ** 2))
    baseline_sum = float(np.sum((exp - float(np.mean(exp))) ** 2))
    if baseline_sum <= 1.0e-15:
        return 1.0 if residual_sum <= 1.0e-15 else -math.inf
    return 1.0 - residual_sum / baseline_sum


def fit_quality_metrics(params: ModelParameters, trace: ExperimentTrace, d_eps: float) -> Dict[str, float]:
    model = YashSlackMaxwellFractureModel(params)
    sim = model.simulate_mean_field(trace.strain_rate, eps_max=failure_check_eps_max(trace, d_eps), d_eps=d_eps)
    fitted = np.interp(trace.strain, sim.strain, sim.stress)
    exp_peak_index = int(np.nanargmax(trace.stress))
    sim_peak_index = int(np.nanargmax(fitted))
    exp_peak_strain = float(trace.strain[exp_peak_index])
    sim_peak_strain = float(trace.strain[sim_peak_index])
    exp_peak_stress = float(np.nanmax(trace.stress))
    sim_peak_stress = float(np.nanmax(fitted))
    strain_scale = max(abs(exp_peak_strain), d_eps, 1.0e-12)
    stress_scale = max(abs(exp_peak_stress), 1.0e-12)
    failure_strain = complete_failure_strain(sim)
    failure_stress = stress_before_complete_failure(sim)
    effective_failure_strain, effective_failure_stress = effective_failure_residual_point(sim)
    break_events = all_break_events(sim)
    latest_break_strain = float(np.nanmax(break_events)) if break_events.size else math.nan
    earliest_break_strain = float(np.nanmin(break_events)) if break_events.size else math.nan
    early_break_count = float(np.count_nonzero(break_events < EARLY_BREAK_MIN_STRAIN)) if break_events.size else 0.0
    branch_break_count, total_branch_count = total_branch_break_count(sim)
    spring_branch_broken = 1.0 if math.isfinite(float(sim.spring_break)) else 0.0
    maxwell_branch_break_count = float(np.count_nonzero(np.isfinite(sim.branch_break)))
    maxwell_branch_count = float(np.asarray(sim.branch_break).size)
    maxwell_branch_unbroken_count = max(0.0, maxwell_branch_count - maxwell_branch_break_count)
    near_complete_branch_gate = (
        spring_branch_broken >= 1.0 and maxwell_branch_unbroken_count <= float(ACCEPTED_UNBROKEN_MAXWELL_BRANCHES)
    )
    branch_failure_fraction = float(branch_break_count) / float(total_branch_count)
    peak_strain_signed_error = (sim_peak_strain - exp_peak_strain) / strain_scale
    peak_stress_signed_error = (sim_peak_stress - exp_peak_stress) / stress_scale
    failure_strain_signed_error = (
        (failure_strain - exp_peak_strain) / strain_scale if math.isfinite(failure_strain) else math.inf
    )
    failure_stress_signed_error = (
        (failure_stress - exp_peak_stress) / stress_scale if math.isfinite(failure_stress) else math.inf
    )
    return {
        "exp_peak_strain": exp_peak_strain,
        "sim_peak_strain": sim_peak_strain,
        "exp_peak_stress": exp_peak_stress,
        "sim_peak_stress": sim_peak_stress,
        "peak_strain_signed_error": peak_strain_signed_error,
        "peak_strain_error": abs(sim_peak_strain - exp_peak_strain) / strain_scale,
        "peak_stress_signed_error": peak_stress_signed_error,
        "peak_stress_error": abs(sim_peak_stress - exp_peak_stress) / stress_scale,
        "failure_strain": failure_strain,
        "failure_stress": failure_stress,
        "failure_strain_signed_error": failure_strain_signed_error,
        "failure_strain_error": abs(failure_strain_signed_error),
        "failure_stress_signed_error": failure_stress_signed_error,
        "failure_stress_error": abs(failure_stress_signed_error),
        "branch_break_count": float(branch_break_count),
        "total_branch_count": float(total_branch_count),
        "spring_branch_broken": spring_branch_broken,
        "maxwell_branch_break_count": maxwell_branch_break_count,
        "maxwell_branch_count": maxwell_branch_count,
        "maxwell_branch_unbroken_count": maxwell_branch_unbroken_count,
        "near_complete_branch_failure_gate": 1.0 if near_complete_branch_gate else 0.0,
        "complete_failure_reached": 1.0 if math.isfinite(failure_strain) else 0.0,
        "earliest_break_strain": earliest_break_strain,
        "early_break_count": early_break_count,
        "latest_break_strain": latest_break_strain,
        "effective_failure_residual_strain": effective_failure_strain,
        "effective_failure_residual_stress": effective_failure_stress,
        "effective_failure_residual_active": 1.0 if math.isfinite(effective_failure_strain) else 0.0,
        "branch_failure_fraction": branch_failure_fraction,
        "r_squared": r_squared(np.asarray(trace.stress, dtype=float), fitted),
    }


def finite_float_or_none(value: object) -> float | None:
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    return numeric if math.isfinite(numeric) else None


def branch_failure_diagnostics(
    metrics: Dict[str, float],
    *,
    l_total_break_target: int | None = None,
    visible_break_target_count: int | None = None,
) -> Dict[str, object]:
    spring_broken = int(float(metrics.get("spring_branch_broken", 0.0)) >= 1.0)
    maxwell_count = int(round(float(metrics.get("maxwell_branch_count", 0.0))))
    maxwell_broken = int(round(float(metrics.get("maxwell_branch_break_count", 0.0))))
    maxwell_unbroken = max(0, maxwell_count - maxwell_broken)
    total_count = int(round(float(metrics.get("total_branch_count", 1.0))))
    total_broken = int(round(float(metrics.get("branch_break_count", 0.0))))
    maxwell_breaks_required = max(0, maxwell_count - ACCEPTED_UNBROKEN_MAXWELL_BRANCHES)
    maxwell_breaks_needed_for_gate = max(0, maxwell_breaks_required - maxwell_broken)
    near_complete_gate = spring_broken == 1 and maxwell_unbroken <= ACCEPTED_UNBROKEN_MAXWELL_BRANCHES

    diagnostics: Dict[str, object] = {
        "B_a_spring_broken": spring_broken,
        "B_b_maxwell_broken": maxwell_broken,
        "n_b_maxwell_count": maxwell_count,
        "U_b_maxwell_unbroken": maxwell_unbroken,
        "B_total_branch_count": total_count,
        "B_total_broken": total_broken,
        "U_b_allowed": ACCEPTED_UNBROKEN_MAXWELL_BRANCHES,
        "maxwell_breaks_needed_for_near_complete_gate": maxwell_breaks_needed_for_gate,
        "near_complete_branch_failure_gate": near_complete_gate,
        "complete_failure_reached": bool(float(metrics.get("complete_failure_reached", 0.0)) >= 1.0),
        "complete_failure_strain": finite_float_or_none(metrics.get("failure_strain")),
        "earliest_break_strain": finite_float_or_none(metrics.get("earliest_break_strain")),
        "early_break_count": int(round(float(metrics.get("early_break_count", 0.0)))),
        "latest_break_strain": finite_float_or_none(metrics.get("latest_break_strain")),
        "effective_failure_residual_active": bool(float(metrics.get("effective_failure_residual_active", 0.0)) >= 1.0),
        "effective_failure_residual_strain": finite_float_or_none(metrics.get("effective_failure_residual_strain")),
        "effective_failure_residual_stress": finite_float_or_none(metrics.get("effective_failure_residual_stress")),
        "terminal_break_count_residual_weight": L_TERMINAL_BREAK_COUNT_WEIGHT,
        "terminal_break_count_residual_enabled": L_TERMINAL_BREAK_COUNT_WEIGHT > 0.0,
    }

    if l_total_break_target is not None:
        total_target = max(0, int(l_total_break_target))
        visible_target = max(0, int(visible_break_target_count or 0))
        diagnostics.update(
            {
                "L_total_break_target": total_target,
                "L_visible_break_target_count": visible_target,
                "L_unresolved_terminal_break_target_count": max(0, total_target - visible_target),
            }
        )
    return diagnostics


def branch_failure_diagnostic_text(
    metrics: Dict[str, float],
    *,
    l_total_break_target: int | None = None,
    visible_break_target_count: int | None = None,
) -> str:
    diagnostics = branch_failure_diagnostics(
        metrics,
        l_total_break_target=l_total_break_target,
        visible_break_target_count=visible_break_target_count,
    )
    terminal_text = ""
    if l_total_break_target is not None:
        terminal_text = (
            "; terminal residual "
            f"enabled={diagnostics['terminal_break_count_residual_enabled']} "
            f"weight={diagnostics['terminal_break_count_residual_weight']:.6g}, "
            f"unresolved target={diagnostics['L_unresolved_terminal_break_target_count']}"
        )
    return (
        "branch diagnostics: "
        f"B_a={diagnostics['B_a_spring_broken']}, "
        f"B_b={diagnostics['B_b_maxwell_broken']}, "
        f"n_b={diagnostics['n_b_maxwell_count']}, "
        f"U_b={diagnostics['U_b_maxwell_unbroken']}, "
        f"allowed U_b={diagnostics['U_b_allowed']}, "
        f"Maxwell breaks still needed={diagnostics['maxwell_breaks_needed_for_near_complete_gate']}, "
        f"near_complete_gate={diagnostics['near_complete_branch_failure_gate']}, "
        f"complete_failure_reached={diagnostics['complete_failure_reached']}, "
        f"effective_failure_residual_active={diagnostics['effective_failure_residual_active']}"
        f"{terminal_text}"
    )


def nearest_event_error(events: np.ndarray, target: float, scale: float) -> float:
    finite = finite_events(events)
    if finite.size == 0:
        return 1.0
    return min(float(np.min(np.abs(finite - target))) / max(scale, 1.0e-12), 1.0)


def smooth_array(values: np.ndarray, window: int) -> np.ndarray:
    if values.size < 3 or window <= 1:
        return values.copy()
    window = min(int(window), values.size)
    if window % 2 == 0:
        window -= 1
    if window < 3:
        return values.copy()
    kernel = np.ones(window, dtype=float) / float(window)
    pad = window // 2
    padded = np.pad(values, (pad, pad), mode="edge")
    return np.convolve(padded, kernel, mode="valid")


def merge_close_targets(targets: List[float], min_spacing: float) -> np.ndarray:
    if not targets:
        return np.asarray([], dtype=float)
    sorted_targets = sorted(float(target) for target in targets)
    merged = [sorted_targets[0]]
    for target in sorted_targets[1:]:
        if abs(target - merged[-1]) >= min_spacing:
            merged.append(target)
        else:
            merged[-1] = 0.5 * (merged[-1] + target)
    return np.asarray(merged, dtype=float)


def slope_event_targets(trace: ExperimentTrace, d_eps: float) -> tuple[np.ndarray, np.ndarray]:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size < 8:
        return np.asarray([], dtype=float), np.asarray([], dtype=float)

    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    stress = stress[unique]
    if strain.size < 8:
        return np.asarray([], dtype=float), np.asarray([], dtype=float)

    window = max(3, min(9, 2 * (strain.size // 25) + 1))
    slope = np.gradient(stress, strain)
    slope = smooth_array(slope, window)
    slope_change = np.diff(slope)
    target_strain = 0.5 * (strain[:-1] + strain[1:])
    slope_scale = max(float(np.nanpercentile(np.abs(slope), 90)), 1.0e-12)

    negative = -slope_change[slope_change < 0.0]
    positive = slope_change[slope_change > 0.0]
    if negative.size:
        break_threshold = max(float(np.nanpercentile(negative, 75)), 0.05 * slope_scale)
        break_targets = target_strain[-slope_change >= break_threshold]
    else:
        break_targets = np.asarray([], dtype=float)

    if positive.size:
        recruit_threshold = max(float(np.nanpercentile(positive, 75)), 0.05 * slope_scale)
        recruit_targets = target_strain[slope_change >= recruit_threshold]
    else:
        recruit_targets = np.asarray([], dtype=float)

    min_spacing = max(5.0 * d_eps, 0.02 * max(float(np.nanmax(strain) - np.nanmin(strain)), d_eps))
    return merge_close_targets(list(break_targets), min_spacing), merge_close_targets(list(recruit_targets), min_spacing)


def slope_shape_residuals(strain: np.ndarray, exp_stress: np.ndarray, sim_stress: np.ndarray) -> np.ndarray:
    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress) & np.isfinite(sim_stress)
    strain = strain[finite]
    exp_stress = exp_stress[finite]
    sim_stress = sim_stress[finite]
    if strain.size < 5:
        return np.asarray([], dtype=float)

    order = np.argsort(strain)
    strain = strain[order]
    exp_stress = exp_stress[order]
    sim_stress = sim_stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    exp_stress = exp_stress[unique]
    sim_stress = sim_stress[unique]
    if strain.size < 5:
        return np.asarray([], dtype=float)

    window = max(3, min(9, 2 * (strain.size // 25) + 1))
    exp_slope = smooth_array(np.gradient(exp_stress, strain), window)
    sim_slope = smooth_array(np.gradient(sim_stress, strain), window)
    slope_scale = max(float(np.nanpercentile(np.abs(exp_slope), 90)), 1.0e-12)
    return (sim_slope - exp_slope) / slope_scale


def l_slope_change_indexed_values(
    strain: np.ndarray,
    stress: np.ndarray,
    l_value: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    strain = np.asarray(strain, dtype=float)
    stress = np.asarray(stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size == 0:
        return np.asarray([], dtype=float), np.asarray([], dtype=int), np.asarray([], dtype=float)

    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    stress = stress[unique]

    l_value = int(l_value)
    if l_value <= 0 or strain.size < 2 * l_value + 1:
        return np.asarray([], dtype=float), np.asarray([], dtype=int), np.asarray([], dtype=float)

    centers = np.arange(l_value, strain.size - l_value)
    left_strain = strain[centers] - strain[centers - l_value]
    right_strain = strain[centers + l_value] - strain[centers]
    valid = (left_strain > 1.0e-12) & (right_strain > 1.0e-12)
    centers = centers[valid]
    left_strain = left_strain[valid]
    right_strain = right_strain[valid]
    if centers.size == 0:
        return np.asarray([], dtype=float), np.asarray([], dtype=int), np.asarray([], dtype=float)

    left_slope = (stress[centers] - stress[centers - l_value]) / left_strain
    right_slope = (stress[centers + l_value] - stress[centers]) / right_strain
    return strain, centers, right_slope - left_slope


def l_slope_change_values(strain: np.ndarray, stress: np.ndarray, l_value: int) -> tuple[np.ndarray, np.ndarray]:
    unique_strain, centers, slope_change = l_slope_change_indexed_values(strain, stress, l_value)
    if centers.size == 0:
        return np.asarray([], dtype=float), np.asarray([], dtype=float)
    return unique_strain[centers], slope_change


def measured_strain_spacing_scale(strain: np.ndarray) -> float:
    strain = np.asarray(strain, dtype=float)
    strain = strain[np.isfinite(strain)]
    if strain.size < 2:
        return 0.0

    spacing = np.abs(np.diff(strain))
    spacing = spacing[np.isfinite(spacing) & (spacing > 1.0e-12)]
    if spacing.size == 0:
        return 0.0

    median_spacing = float(np.nanmedian(spacing))
    if not math.isfinite(median_spacing) or median_spacing <= 0.0:
        return 0.0
    return SMOOTH_RELAXATION_BREAK_SKIP_MEDIAN_SPACING_MULTIPLIER * median_spacing


def smooth_relaxation_residuals(
    strain: np.ndarray,
    exp_stress: np.ndarray,
    sim_stress: np.ndarray,
    *,
    l_value: int | None,
    break_targets: Sequence[float] | None,
    event_scale: float,
    stress_scale: float,
    strain_scale: float,
) -> np.ndarray:
    if l_value is None:
        return np.asarray([], dtype=float)

    l_value = int(l_value)
    unique_strain, center_indices, exp_delta = l_slope_change_indexed_values(strain, exp_stress, l_value)
    sim_unique_strain, sim_center_indices, sim_delta = l_slope_change_indexed_values(strain, sim_stress, l_value)
    center_strain = unique_strain[center_indices] if center_indices.size else np.asarray([], dtype=float)
    sim_center_strain = sim_unique_strain[sim_center_indices] if sim_center_indices.size else np.asarray([], dtype=float)
    if center_strain.size == 0 or sim_center_strain.size != center_strain.size:
        return np.asarray([], dtype=float)
    if not np.allclose(center_strain, sim_center_strain, rtol=0.0, atol=1.0e-12):
        return np.asarray([], dtype=float)
    if center_indices.size != sim_center_indices.size or not np.array_equal(center_indices, sim_center_indices):
        return np.asarray([], dtype=float)

    radius = int(SMOOTH_RELAXATION_RADIUS)
    if exp_delta.size < 2 * radius + 1:
        return np.asarray([], dtype=float)

    targets = np.asarray([] if break_targets is None else break_targets, dtype=float)
    targets = targets[np.isfinite(targets)]
    break_skip_distance = measured_strain_spacing_scale(strain)
    slope_scale = max(float(stress_scale) / max(float(strain_scale), 1.0e-12), 1.0e-12)
    width = 2 * radius + 1
    exp_windows = np.lib.stride_tricks.sliding_window_view(exp_delta, width)
    exp_average = np.mean(exp_windows, axis=1)
    selected = (
        np.count_nonzero(exp_windows < 0.0, axis=1) >= SMOOTH_RELAXATION_MIN_NEGATIVE_COUNT
    ) & ~(exp_average >= 0.0)
    if targets.size:
        centers = unique_strain[center_indices[radius:exp_delta.size-radius]]
        distance = centers[:, None] - targets
        near_break = (
            np.any(np.abs(distance) <= break_skip_distance, axis=1)
            if break_skip_distance > 0.0 else
            np.any(np.isclose(distance, 0.0, rtol=0.0, atol=1.0e-12), axis=1)
        )
        selected &= ~near_break
    sim_windows = np.lib.stride_tricks.sliding_window_view(sim_delta, width)
    sim_average = np.mean(sim_windows, axis=1)
    return (sim_average[selected] - exp_average[selected]) / slope_scale


def active_total_stiffness_residuals(
    params: ModelParameters,
    sim,
    strain: np.ndarray,
    stiffness_cap: float | None,
) -> np.ndarray:
    if stiffness_cap is None or not math.isfinite(float(stiffness_cap)) or float(stiffness_cap) <= 0.0:
        return np.asarray([], dtype=float)

    strain = np.asarray(strain, dtype=float)
    strain = strain[np.isfinite(strain)]
    if strain.size == 0:
        return np.asarray([], dtype=float)

    stiffness_cap = float(stiffness_cap)
    active_total = np.zeros_like(strain, dtype=float)

    spring_break = float(getattr(sim, "spring_break", math.nan))
    spring_intact = np.ones_like(strain, dtype=bool)
    if math.isfinite(spring_break):
        spring_intact = strain < spring_break
    active_total += spring_intact.astype(float) * max(float(params.elastic.K0), 0.0)

    branch_breaks = np.asarray(getattr(sim, "branch_break", []), dtype=float)
    for index, branch in enumerate(params.branches):
        branch_break = branch_breaks[index] if index < branch_breaks.size else math.nan
        branch_active = strain >= max(float(branch.slack_strain), 0.0)
        branch_intact = np.ones_like(strain, dtype=bool)
        if math.isfinite(float(branch_break)):
            branch_intact = strain < float(branch_break)
        active_total += (branch_active & branch_intact).astype(float) * max(float(branch.K), 0.0)

    return np.maximum(0.0, (active_total - stiffness_cap) / stiffness_cap)


def cumulative_area_residuals(
    strain: np.ndarray,
    exp_stress: np.ndarray,
    sim_stress: np.ndarray,
    peak_strain: float,
    stress_scale: float,
) -> np.ndarray:
    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress) & np.isfinite(sim_stress)
    strain = strain[finite]
    exp_stress = exp_stress[finite]
    sim_stress = sim_stress[finite]
    if strain.size < 2:
        return np.asarray([], dtype=float)

    order = np.argsort(strain)
    strain = strain[order]
    exp_stress = exp_stress[order]
    sim_stress = sim_stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    exp_stress = exp_stress[unique]
    sim_stress = sim_stress[unique]
    if strain.size < 2:
        return np.asarray([], dtype=float)

    stress_error = sim_stress - exp_stress
    strain_step = np.diff(strain)
    area_step = 0.5 * (stress_error[1:] + stress_error[:-1]) * strain_step
    cumulative_area_error = np.concatenate(([0.0], np.cumsum(area_step)))
    strain_scale = max(abs(float(peak_strain)), float(np.nanmax(strain) - np.nanmin(strain)), 1.0e-12)
    area_scale = max(float(stress_scale) * strain_scale, 1.0e-12)
    return cumulative_area_error / area_scale


def pre_peak_low_stress_residuals(
    strain: np.ndarray,
    exp_stress: np.ndarray,
    sim_stress: np.ndarray,
    peak_strain: float,
    stress_scale: float,
) -> np.ndarray:
    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress) & np.isfinite(sim_stress)
    strain = strain[finite]
    exp_stress = exp_stress[finite]
    sim_stress = sim_stress[finite]
    if strain.size == 0:
        return np.asarray([], dtype=float)

    exp_threshold = PRE_PEAK_LOW_STRESS_EXP_FRACTION * float(stress_scale)
    max_checked_strain = PRE_PEAK_LOW_STRESS_STRAIN_FRACTION * float(peak_strain)
    mask = (strain < max_checked_strain) & (exp_stress >= exp_threshold)
    if not np.any(mask):
        return np.asarray([], dtype=float)

    required_sim_stress = PRE_PEAK_LOW_STRESS_SIM_FRACTION * exp_stress[mask]
    low_stress_error = np.maximum(0.0, required_sim_stress - sim_stress[mask])
    return low_stress_error / max(float(stress_scale), 1.0e-12)


def pre_peak_high_stress_residuals(
    strain: np.ndarray,
    exp_stress: np.ndarray,
    sim_stress: np.ndarray,
    peak_strain: float,
    stress_scale: float,
) -> np.ndarray:
    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress) & np.isfinite(sim_stress)
    strain = strain[finite]
    exp_stress = exp_stress[finite]
    sim_stress = sim_stress[finite]
    if strain.size == 0:
        return np.asarray([], dtype=float)

    exp_threshold = PRE_PEAK_HIGH_STRESS_EXP_FRACTION * float(stress_scale)
    max_checked_strain = PRE_PEAK_HIGH_STRESS_STRAIN_FRACTION * float(peak_strain)
    mask = (strain < max_checked_strain) & (exp_stress >= exp_threshold)
    if not np.any(mask):
        return np.asarray([], dtype=float)

    allowed_sim_stress = PRE_PEAK_HIGH_STRESS_SIM_FACTOR * exp_stress[mask]
    high_stress_error = np.maximum(0.0, sim_stress[mask] - allowed_sim_stress)
    return high_stress_error / max(float(stress_scale), 1.0e-12)


def branch_failure_positive_stress_factor(
    strain: np.ndarray,
    exp_stress: np.ndarray,
    sim_stress: np.ndarray,
    peak_strain: float,
    stress_scale: float,
) -> float:
    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress) & np.isfinite(sim_stress)
    before_peak = finite & (strain <= float(peak_strain))
    if not np.any(before_peak):
        return 0.0
    positive_error = np.maximum(0.0, sim_stress[before_peak] - exp_stress[before_peak])
    return float(np.nanmean(positive_error / max(float(stress_scale), 1.0e-12)))


def early_loading_overshoot_residuals(
    params: ModelParameters,
    strain: np.ndarray,
    exp_stress: np.ndarray,
    strain_rate: float,
    stress_scale: float,
) -> np.ndarray:
    if not params.branches:
        return np.asarray([], dtype=float)

    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress)
    strain = strain[finite]
    exp_stress = exp_stress[finite]
    if strain.size == 0:
        return np.asarray([], dtype=float)

    mask = (strain > 0.0) & (strain < EARLY_LOADING_MAX_STRAIN) & (exp_stress >= 0.0)
    if not np.any(mask):
        return np.asarray([], dtype=float)

    rate = max(abs(float(strain_rate)), 1.0e-12)
    k0 = max(float(params.elastic.K0), 0.0)
    early_stress = k0 * strain[mask]
    for branch in params.branches:
        if branch.slack_strain > 0.0:
            continue
        branch_K = max(float(branch.K), 1.0e-300)
        branch_eta = max(float(branch.eta), 1.0e-300)
        exponent = -branch_K * strain[mask] / max(branch_eta * rate, 1.0e-300)
        early_stress += branch_eta * rate * (1.0 - np.exp(np.maximum(exponent, -700.0)))
    allowed_stress = EARLY_LOADING_OVERSHOOT_FACTOR * exp_stress[mask]
    overshoot = np.maximum(0.0, early_stress - allowed_stress)
    return overshoot / max(float(stress_scale), 1.0e-12)


def measured_stress_magnitude_at_strain(strain: np.ndarray, stress: np.ndarray, target_strain: float) -> float:
    strain = np.asarray(strain, dtype=float)
    stress = np.asarray(stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size == 0:
        return math.nan

    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    strain = strain[unique]
    stress = stress[unique]
    if strain.size == 0 or float(target_strain) > float(strain[-1]):
        return math.nan

    return abs(float(np.interp(float(target_strain), strain, stress)))


def early_break_sigma_c_residuals(
    params: ModelParameters,
    names: Sequence[str],
    strain: np.ndarray,
    exp_stress: np.ndarray,
) -> np.ndarray:
    sigma_at_min_strain = measured_stress_magnitude_at_strain(
        strain,
        exp_stress,
        EARLY_BREAK_MIN_STRAIN,
    )
    if not math.isfinite(sigma_at_min_strain) or sigma_at_min_strain <= 0.0:
        return np.asarray([], dtype=float)

    fitted_names = {normalize_parameter_name(name) for name in names}
    values = []
    if "fracture.sigma_c" in fitted_names:
        spring_sigma_c = max(float(params.fracture.sigma_c), 1.0e-300)
        values.append(max(0.0, math.log(sigma_at_min_strain / spring_sigma_c)))
    for index, branch in enumerate(params.branches):
        if branch.slack_strain <= 0.0 and f"branches.{index}.sigma_c" in fitted_names:
            non_slacked_sigma_c = max(float(branch.sigma_c), 1.0e-300)
            values.append(max(0.0, math.log(sigma_at_min_strain / non_slacked_sigma_c)))
    return np.asarray(values, dtype=float)


def pre_failure_peak_overshoot_residuals(
    strain: np.ndarray,
    sim_stress: np.ndarray,
    peak_strain: float,
    peak_stress: float,
) -> np.ndarray:
    strain = np.asarray(strain, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(sim_stress)
    strain = strain[finite]
    sim_stress = sim_stress[finite]
    if strain.size == 0 or not math.isfinite(float(peak_stress)) or peak_stress <= 0.0:
        return np.asarray([], dtype=float)

    max_checked_strain = PRE_PEAK_LOW_STRESS_STRAIN_FRACTION * float(peak_strain)
    mask = strain < max_checked_strain
    if not np.any(mask):
        return np.asarray([], dtype=float)

    overshoot = np.maximum(0.0, sim_stress[mask] - float(peak_stress))
    return overshoot / max(abs(float(peak_stress)), 1.0e-12)


def zero_stress_residuals(
    strain: np.ndarray,
    exp_stress: np.ndarray,
    sim_stress: np.ndarray,
    peak_strain: float,
) -> np.ndarray:
    strain = np.asarray(strain, dtype=float)
    exp_stress = np.asarray(exp_stress, dtype=float)
    sim_stress = np.asarray(sim_stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(exp_stress) & np.isfinite(sim_stress)
    strain = strain[finite]
    exp_stress = exp_stress[finite]
    sim_stress = sim_stress[finite]
    if strain.size == 0:
        return np.asarray([], dtype=float)

    if not math.isfinite(float(peak_strain)) or peak_strain <= ZERO_STRESS_START_STRAIN:
        return np.asarray([], dtype=float)

    max_checked_strain = ZERO_STRESS_END_STRAIN_FRACTION * float(peak_strain)
    mask = (strain > ZERO_STRESS_START_STRAIN) & (strain < max_checked_strain)
    if not np.any(mask):
        return np.asarray([], dtype=float)

    return (sim_stress[mask] < ZERO_STRESS_THRESHOLD).astype(float)


def zero_stress_region_count(params: ModelParameters, trace: ExperimentTrace, d_eps: float) -> int:
    model = YashSlackMaxwellFractureModel(params)
    sim = model.simulate_mean_field(trace.strain_rate, eps_max=failure_check_eps_max(trace, d_eps), d_eps=d_eps)
    sim_stress = np.interp(trace.strain, sim.strain, sim.stress)
    peak_index = int(np.nanargmax(trace.stress))
    peak_strain = float(trace.strain[peak_index])
    zero_residual = zero_stress_residuals(trace.strain, trace.stress, sim_stress, peak_strain)
    return int(np.count_nonzero(zero_residual > 0.0))


def local_slope_loss(strain: np.ndarray, stress: np.ndarray, target: float, window: float) -> float:
    strain = np.asarray(strain, dtype=float)
    stress = np.asarray(stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size < 4:
        return 0.0

    left = (strain >= target - window) & (strain <= target)
    right = (strain >= target) & (strain <= target + window)
    if np.count_nonzero(left) < 2 or np.count_nonzero(right) < 2:
        return 0.0

    left_slope = float(np.polyfit(strain[left], stress[left], 1)[0])
    right_slope = float(np.polyfit(strain[right], stress[right], 1)[0])
    return max(0.0, (left_slope - right_slope) * window)


def simulated_stress_drop_near_event(sim, target: float, window: float) -> float:
    strain = np.asarray(sim.strain, dtype=float)
    stress = np.asarray(sim.stress, dtype=float)
    if strain.size < 2 or stress.size != strain.size:
        return 0.0

    events = list(finite_events(sim.branch_break))
    spring_break = float(getattr(sim, "spring_break", math.nan))
    if math.isfinite(spring_break):
        events.append(spring_break)

    total_drop = 0.0
    for event in events:
        if abs(float(event) - target) > window:
            continue
        index = int(np.searchsorted(strain, float(event), side="left"))
        if index <= 0 or index >= strain.size:
            continue
        total_drop += max(0.0, float(stress[index - 1] - stress[index]))
    return total_drop


def stress_drop_alignment_residuals(sim, trace: ExperimentTrace, break_targets: np.ndarray, window: float, scale: float) -> np.ndarray:
    if break_targets.size == 0:
        return np.asarray([], dtype=float)
    values = []
    for target in break_targets:
        exp_loss = local_slope_loss(trace.strain, trace.stress, float(target), window)
        sim_drop = simulated_stress_drop_near_event(sim, float(target), window)
        values.append((sim_drop - exp_loss) / scale)
    return np.asarray(values, dtype=float)


def all_break_events(sim) -> np.ndarray:
    events = list(finite_events(sim.branch_break))
    spring_break = float(getattr(sim, "spring_break", math.nan))
    if math.isfinite(spring_break):
        events.append(spring_break)
    return np.asarray(sorted(events), dtype=float)


def simulated_drop_at_break_event(sim, event: float) -> float:
    strain = np.asarray(sim.strain, dtype=float)
    stress = np.asarray(sim.stress, dtype=float)
    if strain.size < 2 or stress.size != strain.size:
        return 0.0

    index = int(np.searchsorted(strain, float(event), side="left"))
    if index <= 0:
        return 0.0
    index = min(index, strain.size - 1)
    return max(0.0, float(stress[index - 1] - stress[index]))


def experimental_l_window_drop(
    trace: ExperimentTrace, target: float, l_value: int,
    *, sorted_curve: tuple[np.ndarray, np.ndarray] | None = None,
) -> float:
    strain, stress = sorted_unique_trace_curve(trace) if sorted_curve is None else sorted_curve
    if strain.size < 2:
        return 0.0
    target_index = int(np.argmin(np.abs(strain - float(target))))
    l_value = max(int(l_value), 1)
    start = max(0, target_index - l_value)
    stop = min(strain.size - 2, target_index + l_value)
    if stop < start:
        return 0.0

    drops = stress[start : stop + 1] - stress[start + 1 : stop + 2]
    if drops.size == 0:
        return 0.0
    return max(0.0, float(np.nanmax(drops)))


def l_break_drop_residuals(
    sim,
    trace: ExperimentTrace,
    break_targets: Sequence[float] | None,
    l_value: int | None,
    event_scale: float,
    stress_scale: float,
) -> np.ndarray:
    if break_targets is None or l_value is None:
        return np.asarray([], dtype=float)

    targets = np.asarray(break_targets, dtype=float)
    targets = targets[np.isfinite(targets)]
    if targets.size == 0:
        return np.asarray([], dtype=float)

    events = all_break_events(sim)
    if events.size == 0:
        return np.full(targets.size, L_BREAK_DROP_MISSING_EVENT_PENALTY, dtype=float)

    values = []
    experimental_curve = sorted_unique_trace_curve(trace)
    scale = max(float(stress_scale), 1.0e-12)
    for target in targets:
        nearest_index = int(np.argmin(np.abs(events - float(target))))
        event = float(events[nearest_index])
        if abs(event - float(target)) > float(event_scale):
            values.append(L_BREAK_DROP_MISSING_EVENT_PENALTY)
            continue
        sim_drop = simulated_drop_at_break_event(sim, event)
        exp_drop = experimental_l_window_drop(trace, float(target), int(l_value), sorted_curve=experimental_curve)
        values.append(max(0.0, (sim_drop - exp_drop) / scale))
    return np.asarray(values, dtype=float)


def l_break_alignment_residuals(sim, break_targets: Sequence[float] | None, event_scale: float) -> np.ndarray:
    if break_targets is None:
        return np.asarray([], dtype=float)
    targets = np.asarray(break_targets, dtype=float)
    targets = targets[np.isfinite(targets)]
    if targets.size == 0:
        return np.asarray([], dtype=float)
    events = all_break_events(sim)
    return np.asarray([nearest_event_error(events, target, event_scale) for target in targets], dtype=float)


def terminal_break_count_residual(
    sim,
    *,
    total_break_target: int | None,
    visible_break_target_count: int,
    peak_strain: float,
    event_scale: float,
) -> np.ndarray:
    if total_break_target is None:
        return np.asarray([], dtype=float)
    total_break_target = max(int(total_break_target), 0)
    terminal_target = max(0, total_break_target - max(int(visible_break_target_count), 0))
    if terminal_target <= 0:
        return np.asarray([], dtype=float)

    events = all_break_events(sim)
    if events.size == 0:
        near_peak_count = 0
    else:
        near_peak_count = int(np.count_nonzero(np.abs(events - float(peak_strain)) <= float(event_scale)))
    return np.asarray(
        [(float(near_peak_count) - float(terminal_target)) / max(float(total_break_target), 1.0)],
        dtype=float,
    )


def active_tau_residual(
    params: ModelParameters,
    peak_strain: float,
    strain_rate: float,
    min_time_step: float,
) -> np.ndarray:
    if not params.branches:
        return np.asarray([], dtype=float)
    rate = max(abs(float(strain_rate)), 1.0e-12)
    peak_strain = float(peak_strain)
    min_time_step = max(float(min_time_step), 1.0e-12)
    residuals_by_branch = []
    for branch in params.branches:
        branch_K = max(float(branch.K), 1.0e-300)
        branch_eta = max(float(branch.eta), 1.0e-300)
        tau = branch_eta / branch_K
        recruitment_strain = max(float(branch.slack_strain), 0.0)
        active_time = max((peak_strain - recruitment_strain) / rate, min_time_step)
        tau_limit = ACTIVE_TAU_TIME_FACTOR * active_time
        residuals_by_branch.append(max(0.0, math.log(tau / tau_limit)))
    return np.asarray(residuals_by_branch, dtype=float)


def experimental_time_step(trace: ExperimentTrace, d_eps: float) -> float:
    time_values = np.asarray(trace.time, dtype=float)
    time_values = time_values[np.isfinite(time_values)]
    if time_values.size >= 2:
        time_values = np.sort(time_values)
        time_span = float(time_values[-1] - time_values[0])
        if math.isfinite(time_span) and time_span > 0.0:
            return max(time_span / float(time_values.size - 1), 1.0e-12)

    return max(float(d_eps) / max(abs(float(trace.strain_rate)), 1.0e-12), 1.0e-12)


def tau_min_residual(params: ModelParameters, min_time_step: float) -> np.ndarray:
    if not params.branches:
        return np.asarray([], dtype=float)

    min_time_step = max(float(min_time_step), 1.0e-12)
    residuals_by_branch = []
    for branch in params.branches:
        branch_K = max(float(branch.K), 1.0e-300)
        branch_eta = max(float(branch.eta), 1.0e-300)
        residuals_by_branch.append(max(0.0, math.log((branch_K * min_time_step) / branch_eta)))
    return np.asarray(residuals_by_branch, dtype=float)


def residuals(
    encoded_values: Sequence[float],
    base_params: ModelParameters,
    names: Sequence[str],
    trace: ExperimentTrace,
    d_eps: float,
    recruited_branch_count: int,
    fit_target: str,
    l_break_targets: Sequence[float] | None = None,
    l_total_break_target: int | None = None,
    l_value: int | None = None,
    active_stiffness_cap: float | None = None,
) -> np.ndarray:
    decoded = {name: decode_value(name, float(value)) for name, value in zip(names, encoded_values)}
    params = make_params(base_params, names, encoded_values, recruited_branch_count)
    model = YashSlackMaxwellFractureModel(params)
    eps_max = failure_check_eps_max(trace, d_eps) if fit_target == "stress" else max(float(np.max(trace.strain)), d_eps)
    sim = model.simulate_mean_field(trace.strain_rate, eps_max=eps_max, d_eps=d_eps)
    target_stress = sim.gamma if fit_target == "gamma" else sim.stress
    fit_strain = trace.strain
    exp_stress = trace.stress
    sim_stress = np.interp(fit_strain, sim.strain, target_stress)
    scale = max(float(np.nanmax(np.abs(trace.stress))), 1.0e-12)
    stress_weight = 0.25 + 0.75 * np.clip(np.abs(exp_stress) / scale, 0.0, 1.0)
    pieces = [stress_weight * (sim_stress - exp_stress) / scale]

    if fit_target == "stress":
        exp_peak_index = int(np.nanargmax(exp_stress))
        sim_peak_index = int(np.nanargmax(sim_stress))
        exp_peak_strain = float(fit_strain[exp_peak_index])
        sim_peak_strain = float(fit_strain[sim_peak_index])
        exp_peak_stress = float(np.nanmax(exp_stress))
        sim_peak_stress = float(np.nanmax(sim_stress))
        strain_scale = max(abs(exp_peak_strain), d_eps, 1.0e-12)

        tau_min = experimental_time_step(trace, d_eps)
        tau_min_penalty = tau_min_residual(params, tau_min)
        if tau_min_penalty.size:
            pieces.append(TAU_MIN_WEIGHT * tau_min_penalty)

        tau_residual = active_tau_residual(params, exp_peak_strain, trace.strain_rate, tau_min)
        if tau_residual.size:
            pieces.append(ACTIVE_TAU_WEIGHT * tau_residual)

        early_loading_residual = early_loading_overshoot_residuals(params, fit_strain, exp_stress, trace.strain_rate, scale)
        if early_loading_residual.size:
            pieces.append(EARLY_LOADING_OVERSHOOT_WEIGHT * early_loading_residual)

        early_break_sigma_c_residual = early_break_sigma_c_residuals(params, names, fit_strain, exp_stress)
        if early_break_sigma_c_residual.size:
            pieces.append(EARLY_BREAK_WEIGHT * early_break_sigma_c_residual)

        area_residual = cumulative_area_residuals(fit_strain, exp_stress, sim_stress, exp_peak_strain, scale)
        if area_residual.size:
            pieces.append(AREA_SHAPE_WEIGHT * area_residual)

        peak_overshoot_residual = pre_failure_peak_overshoot_residuals(
            fit_strain,
            sim_stress,
            exp_peak_strain,
            exp_peak_stress,
        )
        if peak_overshoot_residual.size:
            pieces.append(PRE_FAILURE_PEAK_OVERSHOOT_WEIGHT * peak_overshoot_residual)

        zero_residual = zero_stress_residuals(fit_strain, exp_stress, sim_stress, exp_peak_strain)
        if zero_residual.size:
            pieces.append(ZERO_STRESS_WEIGHT * zero_residual)

        low_stress_residual = pre_peak_low_stress_residuals(fit_strain, exp_stress, sim_stress, exp_peak_strain, scale)
        if low_stress_residual.size:
            pieces.append(PRE_PEAK_LOW_STRESS_WEIGHT * low_stress_residual)

        high_stress_residual = pre_peak_high_stress_residuals(fit_strain, exp_stress, sim_stress, exp_peak_strain, scale)
        if high_stress_residual.size:
            pieces.append(PRE_PEAK_HIGH_STRESS_WEIGHT * high_stress_residual)

        active_stiffness_residual = active_total_stiffness_residuals(
            params,
            sim,
            fit_strain,
            active_stiffness_cap,
        )
        if active_stiffness_residual.size:
            pieces.append(ACTIVE_STIFFNESS_WEIGHT * active_stiffness_residual)

        slope_residual = slope_shape_residuals(fit_strain, exp_stress, sim_stress)
        if slope_residual.size:
            pieces.append(SLOPE_SHAPE_WEIGHT * slope_residual)

        pieces.append(np.asarray([PEAK_STRAIN_WEIGHT * (sim_peak_strain - exp_peak_strain) / strain_scale]))

        pieces.append(np.asarray([PEAK_STRESS_WEIGHT * (sim_peak_stress - exp_peak_stress) / scale]))

        pieces.append(np.asarray([FINAL_STRESS_WEIGHT * (sim_stress[-1] - exp_stress[-1]) / scale]))

        failure_strain, failure_stress = effective_failure_residual_point(sim)
        if math.isfinite(failure_strain):
            failure_strain_error = (failure_strain - exp_peak_strain) / strain_scale
            if math.isfinite(failure_stress):
                failure_stress_error = (failure_stress - exp_peak_stress) / scale
            else:
                failure_stress_error = 1.0
        else:
            failure_strain_error = (float(sim.strain[-1]) - exp_peak_strain) / strain_scale
            failure_stress_error = 1.0
        pieces.append(np.asarray([COMPLETE_FAILURE_STRAIN_WEIGHT * failure_strain_error]))
        pieces.append(np.asarray([COMPLETE_FAILURE_STRESS_WEIGHT * failure_stress_error]))

        l_target_count = 0 if l_break_targets is None else int(np.count_nonzero(np.isfinite(np.asarray(l_break_targets, dtype=float))))
        use_l_event_targets = l_target_count > 0
        break_targets, recruit_targets = slope_event_targets(trace, d_eps)
        event_scale = max(0.05 * exp_peak_strain, 5.0 * d_eps, 1.0e-12)
        smooth_residual = smooth_relaxation_residuals(
            fit_strain,
            exp_stress,
            sim_stress,
            l_value=l_value,
            break_targets=l_break_targets,
            event_scale=event_scale,
            stress_scale=scale,
            strain_scale=strain_scale,
        )
        if smooth_residual.size:
            pieces.append(SMOOTH_RELAXATION_WEIGHT * smooth_residual)
        if break_targets.size:
            if not use_l_event_targets:
                pieces.append(
                    EVENT_ALIGNMENT_WEIGHT
                    * np.asarray([nearest_event_error(sim.branch_break, target, event_scale) for target in break_targets], dtype=float)
                )
            stress_drop_residual = stress_drop_alignment_residuals(sim, trace, break_targets, event_scale, scale)
            if stress_drop_residual.size:
                pieces.append(STRESS_DROP_ALIGNMENT_WEIGHT * stress_drop_residual)
        if recruit_targets.size and not use_l_event_targets:
            pieces.append(
                EVENT_ALIGNMENT_WEIGHT
                * np.asarray([nearest_event_error(sim.branch_recruit, target, event_scale) for target in recruit_targets], dtype=float)
            )
        l_break_residual = l_break_alignment_residuals(sim, l_break_targets, event_scale)
        if l_break_residual.size:
            pieces.append(L_BREAK_ALIGNMENT_WEIGHT * l_break_residual)
        l_break_drop_residual = l_break_drop_residuals(
            sim,
            trace,
            l_break_targets,
            l_value,
            event_scale,
            scale,
        )
        if l_break_drop_residual.size:
            pieces.append(L_BREAK_DROP_WEIGHT * l_break_drop_residual)
        if L_TERMINAL_BREAK_COUNT_WEIGHT > 0.0:
            l_terminal_residual = terminal_break_count_residual(
                sim,
                total_break_target=l_total_break_target,
                visible_break_target_count=l_target_count,
                peak_strain=exp_peak_strain,
                event_scale=event_scale,
            )
            if l_terminal_residual.size:
                pieces.append(L_TERMINAL_BREAK_COUNT_WEIGHT * l_terminal_residual)
        broken_branch_count, total_branch_count = total_branch_break_count(sim)
        maxwell_branch_count = int(np.asarray(sim.branch_break).size)
        maxwell_break_count = int(np.count_nonzero(np.isfinite(sim.branch_break)))
        maxwell_unbroken = max(0, maxwell_branch_count - maxwell_break_count)
        spring_unbroken = 0 if math.isfinite(float(sim.spring_break)) else 1
        total_branch_count = max(int(total_branch_count), 1)
        accepted_shortfall = (
            spring_unbroken + max(0, maxwell_unbroken - ACCEPTED_UNBROKEN_MAXWELL_BRANCHES)
        ) / float(total_branch_count)
        completion_shortfall = max(0.0, BRANCH_FAILURE_FRACTION_TARGET - float(broken_branch_count) / float(total_branch_count))
        branch_failure_stress_factor = branch_failure_positive_stress_factor(
            fit_strain,
            exp_stress,
            sim_stress,
            exp_peak_strain,
            scale,
        )
        pieces.append(
            np.asarray(
                [BRANCH_FAILURE_ACCEPTANCE_WEIGHT * branch_failure_stress_factor * accepted_shortfall],
                dtype=float,
            )
        )
        pieces.append(
            np.asarray(
                [BRANCH_FAILURE_COMPLETION_WEIGHT * branch_failure_stress_factor * completion_shortfall],
                dtype=float,
            )
        )

    slacks = [branch.slack_strain for branch in params.branches]
    slack_violations = [max(0.0, slacks[i] - slacks[i + 1]) for i in range(len(slacks) - 1)]
    if slack_violations:
        pieces.append(100.0 * np.asarray(slack_violations, dtype=float))
    if "distribution.slack_min" in decoded and "distribution.slack_max" in decoded:
        slack_range_violation = max(0.0, decoded["distribution.slack_min"] - decoded["distribution.slack_max"] + 1.0e-6)
        pieces.append(np.asarray([100.0 * slack_range_violation], dtype=float))
    return np.concatenate(pieces)


class FitObjective:
    def __init__(
        self,
        base_params: ModelParameters,
        names: Sequence[str],
        trace: ExperimentTrace,
        d_eps: float,
        max_nfev: int,
        recruited_branch_count: int,
        fit_target: str,
        show_progress: bool,
        l_break_targets: Sequence[float] | None = None,
        l_total_break_target: int | None = None,
        l_value: int | None = None,
        active_stiffness_cap: float | None = None,
    ) -> None:
        self.base_params = base_params
        self.names = names
        self.trace = trace
        self.d_eps = d_eps
        self.recruited_branch_count = recruited_branch_count
        self.fit_target = fit_target
        self.l_break_targets = l_break_targets
        self.l_total_break_target = l_total_break_target
        self.l_value = l_value
        self.active_stiffness_cap = active_stiffness_cap
        self.eval_count = 0
        self._owner_pid = os.getpid()
        self.progress = ProgressBar(f"Fitting {trace.trace_id}", max_nfev * (len(names) + 1), show_progress)

    def __call__(self, encoded_values: Sequence[float]) -> np.ndarray:
        values = residuals(
            encoded_values,
            self.base_params,
            self.names,
            self.trace,
            self.d_eps,
            self.recruited_branch_count,
            self.fit_target,
            self.l_break_targets,
            self.l_total_break_target,
            self.l_value,
            self.active_stiffness_cap,
        )
        # SciPy copies this callable to derivative workers; only its owner reports nfev.
        if os.getpid() == self._owner_pid:
            self.eval_count += 1
            rms = float(np.sqrt(np.mean(values * values))) if values.size else math.nan
            self.progress.update(self.eval_count, detail=f"rms residual: {rms:.4g}")
        return values

    def finish(self, result_cost: float) -> None:
        self.progress.total = max(self.eval_count, 1)
        self.progress.finish(detail=f"cost: {result_cost:.6g}; main-process calls: {self.eval_count}")


class FitQualityError(ValueError):
    pass


class StagnationCallback:
    def __init__(
        self,
        *,
        patience: int = STAGNATION_ITERATIONS,
        relative_improvement: float = STAGNATION_RELATIVE_IMPROVEMENT,
        minimum_evaluations: int = 0,
        evaluation_count_getter=None,
    ) -> None:
        self.patience = max(int(patience), 1)
        self.relative_improvement = max(float(relative_improvement), 0.0)
        self.minimum_evaluations = max(int(minimum_evaluations), 0)
        self.evaluation_count_getter = evaluation_count_getter
        self.best_cost = math.inf
        self.stale_iterations = 0
        self.iterations = 0
        self.stopped = False

    def current_evaluations(self, intermediate_result) -> int:
        nfev = getattr(intermediate_result, "nfev", None)
        if nfev is not None:
            try:
                return max(int(nfev), 0)
            except (TypeError, ValueError):
                pass
        if self.evaluation_count_getter is not None:
            try:
                return max(int(self.evaluation_count_getter()), 0)
            except (TypeError, ValueError):
                return 0
        return 0

    def __call__(self, intermediate_result) -> None:
        cost = float(getattr(intermediate_result, "cost", math.inf))
        self.iterations += 1
        if not math.isfinite(cost):
            self.stale_iterations += 1
        elif not math.isfinite(self.best_cost):
            self.best_cost = cost
            self.stale_iterations = 0
        else:
            improvement = self.best_cost - cost
            relative = improvement / max(abs(self.best_cost), 1.0)
            if relative > self.relative_improvement:
                self.best_cost = cost
                self.stale_iterations = 0
            else:
                self.stale_iterations += 1
        if self.current_evaluations(intermediate_result) < self.minimum_evaluations:
            self.stale_iterations = 0
            return
        if self.stale_iterations >= self.patience:
            self.stopped = True
            raise StopIteration


def clamp_fit_value(name: str, value: float) -> float:
    lo, hi = DEFAULT_BOUNDS[bound_key(name)]
    return min(max(float(value), lo), hi)


def curve_scales(trace: ExperimentTrace) -> Dict[str, float]:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size < 2:
        return {
            "early_slope": 1.0,
            "peak_secant": 1.0,
            "peak_strain": 1.0,
            "peak_stress": 1.0,
            "time_to_peak": 1.0,
        }

    peak_index = int(np.nanargmax(stress))
    peak_strain = max(float(strain[peak_index]), 1.0e-8)
    peak_stress = max(float(stress[peak_index]), 1.0e-8)
    early_limit = max(0.2 * peak_strain, float(strain[min(max(strain.size // 5, 1), strain.size - 1)]))
    early = strain <= early_limit
    if int(np.sum(early)) < 2:
        early = np.arange(strain.size) <= max(1, strain.size // 5)
    early_strain = strain[early]
    early_stress = stress[early]
    strain_span = float(np.nanmax(early_strain) - np.nanmin(early_strain))
    if strain_span <= 1.0e-12:
        early_slope = peak_stress / peak_strain
    else:
        early_slope = float(np.polyfit(early_strain, early_stress, 1)[0])
    peak_secant = peak_stress / peak_strain
    time_to_peak = peak_strain / max(abs(float(trace.strain_rate)), 1.0e-12)
    return {
        "early_slope": max(abs(early_slope), 1.0e-8),
        "peak_secant": max(abs(peak_secant), 1.0e-8),
        "peak_strain": peak_strain,
        "peak_stress": peak_stress,
        "time_to_peak": max(time_to_peak, 1.0e-8),
    }


def sorted_unique_trace_curve(trace: ExperimentTrace) -> tuple[np.ndarray, np.ndarray]:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size == 0:
        return strain, stress

    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    return strain[unique], stress[unique]


def nearest_trace_point(trace: ExperimentTrace, target_strain: float) -> tuple[float, float] | None:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size == 0:
        return None
    index = int(np.nanargmin(np.abs(strain - float(target_strain))))
    return float(strain[index]), float(stress[index])


def experimental_stress_at_strain(trace: ExperimentTrace, strain_value: float) -> float:
    strain, stress = sorted_unique_trace_curve(trace)
    if strain.size == 0:
        return 0.0
    if strain.size == 1:
        return float(stress[0])
    return float(np.interp(float(strain_value), strain, stress))


def maxwell_constant_rate_factor(tau: float, strain_rate: float, active_time: float) -> float:
    tau = float(tau)
    active_time = float(active_time)
    rate = max(abs(float(strain_rate)), 1.0e-12)
    if tau <= 0.0 or active_time <= 0.0:
        return 0.0
    exponent = -active_time / tau
    loading_fraction = 1.0 if exponent < -700.0 else -math.expm1(exponent)
    return tau * rate * loading_fraction


def maxwell_constant_rate_stress(K: float, eta: float, slack_strain: float, strain_value: float, strain_rate: float) -> float:
    K = float(K)
    eta = float(eta)
    if K <= 0.0 or eta <= 0.0:
        return 0.0

    active_strain = float(strain_value) - float(slack_strain)
    if active_strain <= 0.0:
        return 0.0

    rate = max(abs(float(strain_rate)), 1.0e-12)
    tau = eta / K
    active_time = active_strain / rate
    return K * maxwell_constant_rate_factor(tau, rate, active_time)


def branch_start_value(
    base_params: ModelParameters,
    overrides: Dict[str, float],
    branch_index: int,
    field: str,
) -> float:
    branch_name = f"branches.{branch_index}.{field}"
    if branch_name in overrides:
        return float(overrides[branch_name])
    if field in {"K", "eta"}:
        if base_params.branches[branch_index].slack_strain <= 0.0:
            distribution_name = f"distribution.non_slacked_{field}"
        else:
            distribution_name = f"distribution.recruited_{field}"
        if distribution_name in overrides:
            return float(overrides[distribution_name])
    if field in {"k0", "sigma_c"}:
        fracture_name = f"fracture.{field}"
        if fracture_name in overrides:
            return float(overrides[fracture_name])
    return float(get_nested(base_params, branch_name))


def finite_sorted_targets(values: Sequence[float] | None) -> np.ndarray:
    if values is None:
        return np.asarray([], dtype=float)
    targets = np.asarray(values, dtype=float)
    targets = targets[np.isfinite(targets)]
    if targets.size == 0:
        return np.asarray([], dtype=float)
    return np.unique(np.sort(targets))


def branch_start_break_target(
    branch_rank: int,
    branch_count: int,
    recruitment_strain: float,
    break_targets: np.ndarray,
    peak_strain: float,
    d_eps: float,
) -> float:
    minimum_target = float(recruitment_strain) + max(float(d_eps), 1.0e-12)
    if break_targets.size:
        target_index = int(math.floor(((int(branch_rank) + 1) * break_targets.size) / (int(branch_count) + 1)))
        target_index = min(max(target_index, 0), break_targets.size - 1)
        for target in break_targets[target_index:]:
            if float(target) >= minimum_target:
                return float(target)
    return max(float(peak_strain), minimum_target)


def branch_start_sigma_c(
    recruitment_strain: float,
    target_stress: float,
    trace: ExperimentTrace,
    peak_stress: float,
) -> float:
    if recruitment_strain <= 0.0:
        lower = measured_stress_magnitude_at_strain(
            np.asarray(trace.strain, dtype=float),
            np.asarray(trace.stress, dtype=float),
            EARLY_BREAK_MIN_STRAIN,
        )
        if not math.isfinite(lower) or lower <= 0.0:
            lower = DEFAULT_BOUNDS["branches.*.sigma_c"][0]
    else:
        lower = RECRUITED_BRANCH_SIGMA_C_LOWER_BOUND_KPA
    upper = max(float(peak_stress), lower, 1.0e-12)
    return min(max(abs(float(target_stress)), lower), upper)


def branch_start_k0_from_target(
    threshold: float,
    K: float,
    eta: float,
    sigma_c: float,
    recruitment_strain: float,
    target_break_strain: float,
    strain_rate: float,
    d_eps: float,
) -> float:
    active_strain = float(target_break_strain) - float(recruitment_strain)
    if active_strain <= 0.0:
        return DEFAULT_BOUNDS["branches.*.k0"][1]

    rate = max(abs(float(strain_rate)), 1.0e-12)
    step_count = max(1, int(math.ceil(active_strain / max(float(d_eps), 1.0e-12))))
    d_strain = active_strain / float(step_count)
    dt = d_strain / rate
    strains = float(recruitment_strain) + d_strain * np.arange(1, step_count + 1, dtype=float)
    stresses = np.asarray(
        [
            maxwell_constant_rate_stress(K, eta, recruitment_strain, strain_value, strain_rate)
            for strain_value in strains
        ],
        dtype=float,
    )
    exponent = np.clip(np.abs(stresses) / max(float(sigma_c), 1.0e-15), -700.0, 700.0)
    integral = float(np.sum(np.exp(exponent)) * dt)
    if not math.isfinite(integral) or integral <= 0.0:
        return DEFAULT_BOUNDS["branches.*.k0"][1]
    return clamp_fit_value("branches.0.k0", float(threshold) / integral)


def apply_branch_specific_rupture_start(
    overrides: Dict[str, float],
    base_params: ModelParameters,
    names: Sequence[str],
    trace: ExperimentTrace,
    scales: Dict[str, float],
    l_break_targets: Sequence[float] | None,
    d_eps: float,
) -> Dict[str, float]:
    fitted_names = {normalize_parameter_name(name) for name in names}
    branch_indices = [
        index
        for index in range(len(base_params.branches))
        if f"branches.{index}.k0" in fitted_names or f"branches.{index}.sigma_c" in fitted_names
    ]
    if not branch_indices:
        return overrides

    result = dict(overrides)
    sorted_indices = sorted(
        branch_indices,
        key=lambda index: float(base_params.branches[index].slack_strain),
    )
    break_targets = finite_sorted_targets(l_break_targets)
    peak_strain = float(scales["peak_strain"])
    peak_stress = float(scales["peak_stress"])
    # The simulator reserves the first seeded rupture-threshold draw for the spring.
    thresholds = YashSlackMaxwellFractureModel(base_params).rupture_thresholds(1 + len(base_params.branches))[1:]

    for rank, branch_index in enumerate(sorted_indices):
        branch = base_params.branches[branch_index]
        recruitment_strain = float(branch.slack_strain)
        target_break_strain = branch_start_break_target(
            rank,
            len(sorted_indices),
            recruitment_strain,
            break_targets,
            peak_strain,
            d_eps,
        )
        K = max(branch_start_value(base_params, result, branch_index, "K"), DEFAULT_BOUNDS["branches.*.K"][0])
        eta = max(branch_start_value(base_params, result, branch_index, "eta"), DEFAULT_BOUNDS["branches.*.eta"][0])
        target_stress = maxwell_constant_rate_stress(
            K,
            eta,
            recruitment_strain,
            target_break_strain,
            trace.strain_rate,
        )
        sigma_c = branch_start_sigma_c(recruitment_strain, target_stress, trace, peak_stress)
        if f"branches.{branch_index}.sigma_c" in fitted_names:
            result[f"branches.{branch_index}.sigma_c"] = sigma_c
        if f"branches.{branch_index}.k0" in fitted_names:
            threshold = float(thresholds[branch_index]) if branch_index < thresholds.size else 1.0
            result[f"branches.{branch_index}.k0"] = branch_start_k0_from_target(
                threshold,
                K,
                eta,
                sigma_c,
                recruitment_strain,
                target_break_strain,
                trace.strain_rate,
                d_eps,
            )
    return result


def weighted_start_multiplier(strain_value: float, peak_strain: float) -> float:
    minimum_strain = float(MIN_RECRUITMENT_STRAIN)
    peak_strain = float(peak_strain)
    if peak_strain <= minimum_strain:
        return 1.0

    position = (float(strain_value) - minimum_strain) / (peak_strain - minimum_strain)
    position = min(1.0, max(0.0, position))
    return 1.0 + (SEQUENTIAL_START_MAX_STRESS_WEIGHT - 1.0) * position


def early_sls_start_values(
    trace: ExperimentTrace,
    scales: Dict[str, float],
    non_slacked_indices: Sequence[int] = (0,),
) -> Dict[str, float] | None:
    if not non_slacked_indices:
        return None
    first_point = nearest_trace_point(trace, 0.5 * float(MIN_RECRUITMENT_STRAIN))
    second_point = nearest_trace_point(trace, float(MIN_RECRUITMENT_STRAIN))
    if first_point is None or second_point is None:
        return None

    eps_a, sigma_a = first_point
    eps_b, sigma_b = second_point
    if eps_a <= 1.0e-12 or eps_b <= 1.0e-12:
        return None

    rate = max(abs(float(trace.strain_rate)), 1.0e-12)
    tau_1 = max(NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * float(scales["time_to_peak"]), 1.0e-12)
    spring_K = sigma_a / eps_a
    if not math.isfinite(spring_K) or spring_K <= 0.0:
        spring_K = DEFAULT_BOUNDS["elastic.K0"][0]
    remaining_b = sigma_b - spring_K * eps_b
    factor_b = maxwell_constant_rate_factor(tau_1, rate, eps_b / rate)

    if remaining_b > 0.0 and factor_b > 0.0:
        maxwell_K = remaining_b / factor_b
    else:
        factor_a = maxwell_constant_rate_factor(tau_1, rate, eps_a / rate)
        determinant = eps_a * factor_b - eps_b * factor_a
        if abs(determinant) <= 1.0e-18:
            return None
        spring_K = (sigma_a * factor_b - sigma_b * factor_a) / determinant
        maxwell_K = (eps_a * sigma_b - eps_b * sigma_a) / determinant

    if not math.isfinite(spring_K) or spring_K <= 0.0:
        spring_K = DEFAULT_BOUNDS["elastic.K0"][0]
    if not math.isfinite(maxwell_K) or maxwell_K <= 0.0:
        remaining_b = sigma_b - spring_K * eps_b
        if remaining_b > 0.0 and factor_b > 0.0:
            maxwell_K = remaining_b / factor_b
        else:
            maxwell_K = DEFAULT_BOUNDS["branches.*.K"][0]

    spring_K = clamp_fit_value("elastic.K0", spring_K)
    maxwell_K = clamp_fit_value("branches.0.K", maxwell_K / len(non_slacked_indices))
    maxwell_eta = clamp_fit_value("branches.0.eta", maxwell_K * tau_1)
    overrides = {
        "elastic.K0": spring_K,
        "distribution.non_slacked_K": maxwell_K,
        "distribution.non_slacked_eta": maxwell_eta,
    }
    for index in non_slacked_indices:
        overrides[f"branches.{index}.K"] = maxwell_K
        overrides[f"branches.{index}.eta"] = maxwell_eta
    return overrides


def assigned_start_stress(
    strain_value: float,
    branch_indices: Sequence[int],
    base_params: ModelParameters,
    overrides: Dict[str, float],
    strain_rate: float,
) -> float:
    stress = float(overrides.get("elastic.K0", get_nested(base_params, "elastic.K0"))) * float(strain_value)
    for index in branch_indices:
        if index < 0 or index >= len(base_params.branches):
            continue
        branch = base_params.branches[index]
        branch_K = overrides.get(f"branches.{index}.K")
        branch_eta = overrides.get(f"branches.{index}.eta")
        if branch_K is None or branch_eta is None:
            continue
        stress += maxwell_constant_rate_stress(
            branch_K,
            branch_eta,
            branch.slack_strain,
            strain_value,
            strain_rate,
        )
    return stress


def sequential_recruitment_start_overrides(
    base_params: ModelParameters,
    trace: ExperimentTrace,
    scales: Dict[str, float],
) -> Dict[str, float] | None:
    non_slacked_indices = [
        index for index, branch in enumerate(base_params.branches) if branch.slack_strain <= 0.0
    ]
    overrides = early_sls_start_values(trace, scales, non_slacked_indices)
    if overrides is None:
        return None

    recruited_indices = sorted(
        (index for index, branch in enumerate(base_params.branches) if branch.slack_strain > 0.0),
        key=lambda index: float(base_params.branches[index].slack_strain),
    )
    if not recruited_indices:
        return overrides

    rate = max(abs(float(trace.strain_rate)), 1.0e-12)
    peak_strain = float(scales["peak_strain"])
    initialized_indices = list(non_slacked_indices)

    recruited_K_values: List[float] = []
    recruited_eta_values: List[float] = []
    recruited_slacks = [float(base_params.branches[index].slack_strain) for index in recruited_indices]

    for order, branch_index in enumerate(recruited_indices):
        slack = float(base_params.branches[branch_index].slack_strain)
        later_slacks = [value for value in recruited_slacks[order + 1 :] if value > slack + 1.0e-12]
        endpoint = later_slacks[0] if later_slacks else peak_strain
        endpoint = min(max(endpoint, slack), peak_strain)
        active_strain = endpoint - slack
        if active_strain <= 1.0e-12:
            branch_K = clamp_fit_value(f"branches.{branch_index}.K", DEFAULT_BOUNDS["branches.*.K"][0])
            branch_eta = clamp_fit_value(f"branches.{branch_index}.eta", DEFAULT_BOUNDS["branches.*.eta"][0])
        else:
            active_time = active_strain / rate
            tau_j = max(SEQUENTIAL_START_RECRUITED_TAU_SECTION_FRACTION * active_time, 1.0e-12)
            weighted_experimental_stress = weighted_start_multiplier(endpoint, peak_strain) * experimental_stress_at_strain(trace, endpoint)
            previous_stress = assigned_start_stress(endpoint, initialized_indices, base_params, overrides, trace.strain_rate)
            target_stress = max(0.0, weighted_experimental_stress - previous_stress)
            factor = maxwell_constant_rate_factor(tau_j, rate, active_time)
            if target_stress <= 0.0 or factor <= 0.0:
                branch_K = DEFAULT_BOUNDS["branches.*.K"][0]
            else:
                branch_K = target_stress / factor
            branch_K = clamp_fit_value(f"branches.{branch_index}.K", branch_K)
            branch_eta = clamp_fit_value(f"branches.{branch_index}.eta", branch_K * tau_j)

        overrides[f"branches.{branch_index}.K"] = branch_K
        overrides[f"branches.{branch_index}.eta"] = branch_eta
        initialized_indices.append(branch_index)
        recruited_K_values.append(branch_K)
        recruited_eta_values.append(branch_eta)

    if recruited_K_values:
        overrides["distribution.recruited_K"] = float(np.mean(recruited_K_values))
        overrides["distribution.recruited_eta"] = float(np.mean(recruited_eta_values))
        overrides["distribution.slack_min"] = min(recruited_slacks)
        overrides["distribution.slack_max"] = max(recruited_slacks)
    return overrides


def encoded_start_vector(base_params: ModelParameters, names: Sequence[str], overrides: Dict[str, float]) -> np.ndarray:
    values = []
    for name in names:
        normalized = normalize_parameter_name(name)
        if normalized in overrides:
            value = overrides[normalized]
        elif normalized.startswith("branches."):
            parts = split_path(normalized)
            branch_index = int(parts[1])
            field = parts[2]
            if base_params.branches[branch_index].slack_strain <= 0.0 and field in {"K", "eta"}:
                value = overrides.get(f"distribution.non_slacked_{field}", get_nested(base_params, normalized))
            elif base_params.branches[branch_index].slack_strain > 0.0 and field in {"K", "eta"}:
                value = overrides.get(f"distribution.recruited_{field}", get_nested(base_params, normalized))
            elif field in {"k0", "sigma_c"}:
                value = overrides.get(f"fracture.{field}", get_nested(base_params, normalized))
            else:
                value = get_nested(base_params, normalized)
        else:
            value = get_nested(base_params, normalized)
        values.append(encode_value(name, clamp_fit_value(name, value)))
    return np.asarray(values, dtype=float)


def optimizer_start_vectors(
    base_params: ModelParameters,
    names: Sequence[str],
    trace: ExperimentTrace,
    recruited_branch_count: int,
    l_break_targets: Sequence[float] | None = None,
    d_eps: float = 0.002,
) -> List[tuple[str, np.ndarray]]:
    scales = curve_scales(trace)
    early_k = scales["early_slope"]
    peak_k = scales["peak_secant"]
    k_scale = max(early_k, peak_k)
    tau_peak = scales["time_to_peak"]
    eta_scale = max(k_scale * tau_peak, 1.0e-8)
    peak_strain = scales["peak_strain"]
    peak_stress = scales["peak_stress"]
    recruited_count = max(int(recruited_branch_count), 1)
    non_slacked_count = max(1, sum(branch.slack_strain <= 0.0 for branch in base_params.branches))
    recruited_k_start = max(peak_k, early_k) / recruited_count
    recruited_eta_start = eta_scale / recruited_count
    total_branch_count = 1 + len(base_params.branches)
    branch_peak_scale = peak_stress / float(total_branch_count)
    default_non_slacked_K = max(get_nested(base_params, "distribution.non_slacked_K"), 1.0e-8)
    default_non_slacked_eta = max(
        default_non_slacked_K * NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * tau_peak,
        1.0e-8,
    )
    early_non_slacked_eta = max(0.65 * early_k * NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * tau_peak / non_slacked_count, 1.0e-8)
    recruited_start_non_slacked_eta = max(0.50 * early_k * NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * tau_peak / non_slacked_count, 1.0e-8)
    sharp_non_slacked_eta = max(0.70 * early_k * NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * tau_peak / non_slacked_count, 1.0e-8)

    starts: List[tuple[str, Dict[str, float]]] = [
        ("default", {"distribution.non_slacked_eta": default_non_slacked_eta}),
    ]
    sequential_start = sequential_recruitment_start_overrides(base_params, trace, scales)
    if sequential_start is not None:
        starts.append(("early SLS sequential recruitment", sequential_start))
    starts.extend(
        [
            (
                "early-slope stiffness",
                {
                    "elastic.K0": 0.35 * early_k,
                    "distribution.non_slacked_K": 0.65 * early_k / non_slacked_count,
                    "distribution.non_slacked_eta": early_non_slacked_eta,
                    "distribution.recruited_K": recruited_k_start,
                    "distribution.recruited_eta": recruited_eta_start,
                    "distribution.slack_min": 0.35 * peak_strain,
                    "distribution.slack_max": 0.95 * peak_strain,
                },
            ),
            (
                "recruited-branch stiffness",
                {
                    "elastic.K0": 0.20 * early_k,
                    "distribution.non_slacked_K": 0.50 * early_k / non_slacked_count,
                    "distribution.non_slacked_eta": recruited_start_non_slacked_eta,
                    "distribution.recruited_K": 2.0 * recruited_k_start,
                    "distribution.recruited_eta": 2.0 * recruited_eta_start,
                    "distribution.slack_min": 0.20 * peak_strain,
                    "distribution.slack_max": 0.85 * peak_strain,
                },
            ),
        ]
    )

    if {"fracture.k0", "fracture.sigma_c"}.intersection(names):
        peak_scale = max(branch_peak_scale, 1.0e-8)
        sigma_c = max(peak_scale, get_nested(base_params, "fracture.sigma_c"))
        target_rate = 1.0 / tau_peak
        k0 = target_rate * math.exp(-peak_scale / sigma_c)
        starts.append(
            (
                "stress-rate peak scale",
                {
                    "elastic.K0": 0.35 * early_k,
                    "distribution.non_slacked_K": 0.65 * early_k / non_slacked_count,
                    "distribution.non_slacked_eta": early_non_slacked_eta,
                    "distribution.recruited_K": recruited_k_start,
                    "distribution.recruited_eta": recruited_eta_start,
                    "distribution.slack_min": 0.30 * peak_strain,
                    "distribution.slack_max": 0.95 * peak_strain,
                    "fracture.k0": k0,
                    "fracture.sigma_c": sigma_c,
                },
            )
        )
        failure_window_time = max((FULL_FAILURE_WINDOW_FRACTION * peak_strain) / max(abs(float(trace.strain_rate)), 1.0e-12), 1.0e-8)
        failure_rate = 5.0 / failure_window_time
        for divisor in (5.0, 10.0):
            sharp_sigma_c = max(peak_scale / divisor, DEFAULT_BOUNDS["fracture.sigma_c"][0])
            sharp_k0 = failure_rate * math.exp(-peak_scale / sharp_sigma_c)
            starts.append(
                (
                    f"sharp stress rupture {divisor:g}",
                    {
                        "elastic.K0": 0.30 * early_k,
                        "distribution.non_slacked_K": 0.70 * early_k / non_slacked_count,
                        "distribution.non_slacked_eta": sharp_non_slacked_eta,
                        "distribution.recruited_K": 1.5 * recruited_k_start,
                        "distribution.recruited_eta": recruited_eta_start,
                        "distribution.slack_min": 0.25 * peak_strain,
                        "distribution.slack_max": 0.95 * peak_strain,
                        "fracture.k0": sharp_k0,
                        "fracture.sigma_c": sharp_sigma_c,
                    },
                )
            )

    vectors: List[tuple[str, np.ndarray]] = []
    seen = set()
    for label, overrides in starts:
        start_overrides = apply_branch_specific_rupture_start(
            overrides,
            base_params,
            names,
            trace,
            scales,
            l_break_targets,
            d_eps,
        )
        vector = encoded_start_vector(base_params, names, start_overrides)
        key = tuple(np.round(vector, 12))
        if key not in seen:
            vectors.append((label, vector))
            seen.add(key)
    return vectors


def alternate_start_vectors(
    base_params: ModelParameters,
    names: Sequence[str],
    trace: ExperimentTrace,
    recruited_branch_count: int,
    l_break_targets: Sequence[float] | None = None,
    d_eps: float = 0.002,
) -> List[tuple[str, np.ndarray]]:
    scales = curve_scales(trace)
    peak_k = scales["peak_secant"]
    early_k = scales["early_slope"]
    tau_peak = scales["time_to_peak"]
    peak_strain = scales["peak_strain"]
    peak_stress = scales["peak_stress"]
    recruited_count = max(int(recruited_branch_count), 1)
    non_slacked_count = max(1, sum(branch.slack_strain <= 0.0 for branch in base_params.branches))
    alternate_load_non_slacked_eta = max(0.10 * peak_k * NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * tau_peak / non_slacked_count, 1.0e-8)
    alternate_early_non_slacked_eta = max(0.20 * peak_k * NON_SLACKED_INITIAL_TAU_PEAK_FRACTION * tau_peak / non_slacked_count, 1.0e-8)

    starts: List[tuple[str, Dict[str, float]]] = [
        (
            "alternate recruited load",
            {
                "elastic.K0": 0.02 * early_k,
                "distribution.non_slacked_K": 0.10 * peak_k / non_slacked_count,
                "distribution.non_slacked_eta": alternate_load_non_slacked_eta,
                "distribution.recruited_K": 0.90 * peak_k / recruited_count,
                "distribution.recruited_eta": 0.90 * peak_k * tau_peak / recruited_count,
                "distribution.slack_min": 0.10 * peak_strain,
                "distribution.slack_max": 0.95 * peak_strain,
            },
        ),
        (
            "alternate early recruitment",
            {
                "elastic.K0": 0.10 * early_k,
                "distribution.non_slacked_K": 0.20 * peak_k / non_slacked_count,
                "distribution.non_slacked_eta": alternate_early_non_slacked_eta,
                "distribution.recruited_K": 1.20 * peak_k / recruited_count,
                "distribution.recruited_eta": 0.60 * peak_k * tau_peak / recruited_count,
                "distribution.slack_min": 0.0,
                "distribution.slack_max": 0.70 * peak_strain,
            },
        ),
    ]

    if {"fracture.k0", "fracture.sigma_c"}.intersection(names):
        for label, off_rate_factor, stress_divisor in (
            ("alternate faster rupture", 1.0, 4.0),
            ("alternate sharp rupture", 3.0, 8.0),
            ("alternate gradual rupture", 0.3, 2.0),
        ):
            starts.append(
                (
                    label,
                    {
                        "elastic.K0": 0.05 * peak_k,
                        "distribution.non_slacked_K": 0.10 * peak_k / non_slacked_count,
                        "distribution.non_slacked_eta": alternate_load_non_slacked_eta,
                        "distribution.recruited_K": 0.90 * peak_k / recruited_count,
                        "distribution.recruited_eta": 0.90 * peak_k * tau_peak / recruited_count,
                        "distribution.slack_min": 0.05 * peak_strain,
                        "distribution.slack_max": 0.95 * peak_strain,
                        "fracture.k0": off_rate_factor / max(tau_peak, 1.0e-8),
                        "fracture.sigma_c": max(peak_stress / (float(1 + len(base_params.branches)) * stress_divisor), DEFAULT_BOUNDS["fracture.sigma_c"][0]),
                    },
                )
            )

    vectors: List[tuple[str, np.ndarray]] = []
    seen = set()
    for label, overrides in starts:
        start_overrides = apply_branch_specific_rupture_start(
            overrides,
            base_params,
            names,
            trace,
            scales,
            l_break_targets,
            d_eps,
        )
        vector = encoded_start_vector(base_params, names, start_overrides)
        key = tuple(np.round(vector, 12))
        if key not in seen:
            vectors.append((label, vector))
            seen.add(key)
    return vectors


def model_parameter_overrides(params: ModelParameters) -> Dict[str, float]:
    branches = list(params.branches)
    non_slacked_branches = [branch for branch in branches if branch.slack_strain <= 0.0]
    non_slacked = non_slacked_branches[0] if non_slacked_branches else None
    recruited = [branch for branch in branches if branch.slack_strain > 0.0]
    if recruited:
        recruited_K = float(np.median([branch.K for branch in recruited]))
        recruited_eta = float(np.median([branch.eta for branch in recruited]))
        slack_min = float(np.min([branch.slack_strain for branch in recruited]))
        slack_max = float(np.max([branch.slack_strain for branch in recruited]))
    elif non_slacked is not None:
        recruited_K = float(non_slacked.K)
        recruited_eta = float(non_slacked.eta)
        slack_min = 0.0
        slack_max = 1.0e-6
    else:
        recruited_K = 1.0
        recruited_eta = 1.0
        slack_min = 0.0
        slack_max = 1.0e-6

    overrides = {
        "elastic.K0": float(params.elastic.K0),
        "distribution.non_slacked_K": float(np.mean([branch.K for branch in non_slacked_branches])) if non_slacked_branches else recruited_K,
        "distribution.non_slacked_eta": float(np.mean([branch.eta for branch in non_slacked_branches])) if non_slacked_branches else recruited_eta,
        "distribution.recruited_K": recruited_K,
        "distribution.recruited_eta": recruited_eta,
        "distribution.slack_min": slack_min,
        "distribution.slack_max": slack_max,
        "fracture.k0": float(params.fracture.k0),
        "fracture.sigma_c": float(params.fracture.sigma_c),
    }
    for index, branch in enumerate(branches):
        overrides[f"branches.{index}.K"] = float(branch.K)
        overrides[f"branches.{index}.eta"] = float(branch.eta)
        overrides[f"branches.{index}.k0"] = float(branch.k0)
        overrides[f"branches.{index}.sigma_c"] = float(branch.sigma_c)
    return overrides


def rupture_fit_parameter_names(names: Sequence[str], field: str) -> List[str]:
    fracture_name = f"fracture.{field}"
    branch_suffix = f".{field}"
    result = []
    for name in names:
        normalized = normalize_parameter_name(name)
        if normalized == fracture_name or (normalized.startswith("branches.") and normalized.endswith(branch_suffix)):
            result.append(normalized)
    return result


def transform_rupture_overrides(
    overrides: Dict[str, float],
    names: Sequence[str],
    field: str,
    transform,
) -> None:
    for name in rupture_fit_parameter_names(names, field):
        if name in overrides:
            overrides[name] = float(transform(float(overrides[name])))


def scale_rupture_overrides(
    overrides: Dict[str, float],
    names: Sequence[str],
    *,
    k0_factor: float = 1.0,
    sigma_c_factor: float = 1.0,
) -> None:
    if k0_factor != 1.0:
        transform_rupture_overrides(overrides, names, "k0", lambda value: value * k0_factor)
    if sigma_c_factor != 1.0:
        transform_rupture_overrides(overrides, names, "sigma_c", lambda value: value * sigma_c_factor)


def set_scaled_rupture_from_source(
    target: Dict[str, float],
    source: Dict[str, float],
    names: Sequence[str],
    *,
    k0_factor: float = 1.0,
    sigma_c_factor: float = 1.0,
) -> None:
    for name in rupture_fit_parameter_names(names, "k0"):
        if name in source:
            target[name] = float(source[name]) * k0_factor
    for name in rupture_fit_parameter_names(names, "sigma_c"):
        if name in source:
            target[name] = float(source[name]) * sigma_c_factor


def keep_slack_bounds_ordered(overrides: Dict[str, float], peak_strain: float) -> None:
    lower_bound, upper_bound = DEFAULT_BOUNDS["distribution.slack_min"]
    slack_min = clamp_fit_value("distribution.slack_min", overrides.get("distribution.slack_min", 0.0))
    slack_max = clamp_fit_value("distribution.slack_max", overrides.get("distribution.slack_max", peak_strain))
    if slack_max <= slack_min:
        span = max(0.02 * max(abs(peak_strain), 1.0e-8), 1.0e-6)
        slack_min = max(lower_bound, min(slack_min, upper_bound - span))
        slack_max = slack_min + span
    overrides["distribution.slack_min"] = slack_min
    overrides["distribution.slack_max"] = clamp_fit_value("distribution.slack_max", slack_max)


def adaptive_start_vectors(
    base_params: ModelParameters,
    names: Sequence[str],
    trace: ExperimentTrace,
    d_eps: float,
    recruited_branch_count: int,
    fitted_params: ModelParameters,
    metrics: Dict[str, float],
    source_label: str,
) -> List[tuple[str, np.ndarray]]:
    if not {"fracture.k0", "fracture.sigma_c"}.intersection(names):
        return []

    short_source_label = source_label.split(" after ")[-1].split(" from ")[-1]
    scales = curve_scales(trace)
    peak_strain = scales["peak_strain"]
    peak_k = scales["peak_secant"]
    recruited_count = max(int(recruited_branch_count), 1)
    overrides = model_parameter_overrides(fitted_params)
    starts: List[tuple[str, Dict[str, float]]] = []

    failure_late = (not math.isfinite(metrics["failure_strain"])) or (
        metrics["failure_strain_signed_error"] > MAX_FAILURE_STRAIN_LATE_ERROR_FRACTION
    )
    failure_early = math.isfinite(metrics["failure_strain"]) and (
        metrics["failure_strain_signed_error"] < -MAX_FAILURE_STRAIN_EARLY_ERROR_FRACTION
    )
    too_few_branches_broke = not near_complete_branch_failure_accepted(metrics)
    peak_too_early = metrics["peak_strain_signed_error"] < -MAX_PEAK_STRAIN_ERROR_FRACTION
    peak_too_late = metrics["peak_strain_signed_error"] > MAX_PEAK_STRAIN_ERROR_FRACTION
    peak_stress_low = metrics["peak_stress_signed_error"] < -MAX_PEAK_STRESS_ERROR_FRACTION
    peak_stress_high = metrics["peak_stress_signed_error"] > MAX_PEAK_STRESS_ERROR_FRACTION
    branch_break_count_accepted = near_complete_branch_failure_accepted(metrics)
    peak_needs_correction = (
        metrics["peak_strain_error"] > MAX_PEAK_STRAIN_ERROR_FRACTION
        or metrics["peak_stress_error"] > MAX_PEAK_STRESS_ERROR_FRACTION
    )
    branch_fraction = float(metrics["branch_failure_fraction"])
    near_complete_failure = (
        not math.isfinite(metrics["failure_strain"])
        and branch_fraction >= NEAR_COMPLETE_BRANCH_FAILURE_FRACTION
    )
    spring_shortfall = max(0.0, 1.0 - float(metrics["spring_branch_broken"]))
    maxwell_unbroken = max(
        0.0,
        float(metrics["maxwell_branch_count"]) - float(metrics["maxwell_branch_break_count"]),
    )
    branch_shortfall = spring_shortfall + max(0.0, maxwell_unbroken - ACCEPTED_UNBROKEN_MAXWELL_BRANCHES)
    relative_branch_shortfall = branch_shortfall / max(float(metrics["total_branch_count"]), 1.0)
    full_failure_shortfall = max(0.0, 1.0 - branch_fraction)
    if math.isfinite(metrics["failure_strain_signed_error"]):
        late_failure_amount = max(0.0, metrics["failure_strain_signed_error"])
    else:
        late_failure_amount = max(relative_branch_shortfall, full_failure_shortfall)
    late_failure_amount = min(max(late_failure_amount, 0.0), 1.0)
    gentle_k0_factor = 1.0 + 2.0 * relative_branch_shortfall + 0.75 * late_failure_amount
    gentle_sigma_factor = 1.0 / (1.0 + relative_branch_shortfall + 0.35 * late_failure_amount)
    stronger_k0_factor = 1.0 + 4.0 * relative_branch_shortfall + 1.50 * late_failure_amount
    stronger_sigma_factor = 1.0 / (1.0 + 2.0 * relative_branch_shortfall + 0.75 * late_failure_amount)
    complete_k0_factor = 1.0 + 6.0 * full_failure_shortfall
    complete_sigma_factor = 1.0 / (1.0 + 3.0 * full_failure_shortfall)
    early_failure_k0_factor = 0.35
    if branch_fraction >= 0.85:
        k0_change_fraction = 0.35
        gentle_k0_factor = 1.0 + k0_change_fraction * (gentle_k0_factor - 1.0)
        stronger_k0_factor = 1.0 + k0_change_fraction * (stronger_k0_factor - 1.0)
        complete_k0_factor = 1.0 + k0_change_fraction * (complete_k0_factor - 1.0)
        early_failure_k0_factor = 1.0 + k0_change_fraction * (early_failure_k0_factor - 1.0)
    if near_complete_failure:
        complete_k0_factor = min(complete_k0_factor, 1.25)
        complete_sigma_factor = max(complete_sigma_factor, 0.90)

    zero_count = zero_stress_region_count(fitted_params, trace, d_eps)
    if zero_count > 0 and "distribution.slack_min" in names:
        earlier_recruitment = dict(overrides)
        earlier_recruitment["distribution.slack_min"] *= 0.50
        keep_slack_bounds_ordered(earlier_recruitment, peak_strain)
        starts.append((f"earlier recruitment after {short_source_label}", earlier_recruitment))

    if metrics["branch_break_count"] == 0:
        rupture = dict(overrides)
        k0_floor = 0.25 / max(scales["time_to_peak"], 1.0e-8)
        sigma_c_ceiling = max(scales["peak_stress"] / 6.0, DEFAULT_BOUNDS["fracture.sigma_c"][0])
        transform_rupture_overrides(
            rupture,
            names,
            "k0",
            lambda value: max(value * 50.0, k0_floor),
        )
        transform_rupture_overrides(
            rupture,
            names,
            "sigma_c",
            lambda value: min(value * 0.50, sigma_c_ceiling),
        )
        keep_slack_bounds_ordered(rupture, peak_strain)
        starts.append((f"adaptive rupture after {short_source_label}", rupture))
        vectors: List[tuple[str, np.ndarray]] = []
        seen = set()
        for label, start_overrides in starts:
            vector = encoded_start_vector(base_params, names, start_overrides)
            key = tuple(np.round(vector, 12))
            if key not in seen:
                vectors.append((label, vector))
                seen.add(key)
        return vectors

    peak_correction_allowed = branch_break_count_accepted or branch_fraction >= 0.85
    if peak_correction_allowed and peak_needs_correction:
        peak_corrected = dict(overrides)
        stress_only_corrected = dict(overrides)
        stress_factor = math.nan
        exp_peak_stress = float(metrics["exp_peak_stress"])
        sim_peak_stress = float(metrics["sim_peak_stress"])
        if math.isfinite(exp_peak_stress) and math.isfinite(sim_peak_stress) and sim_peak_stress > 1.0e-12:
            stress_factor = max(exp_peak_stress / sim_peak_stress, 1.0e-12)
            spring_factor = 1.0 + 0.5 * (stress_factor - 1.0)
            for corrected in (peak_corrected, stress_only_corrected):
                corrected["elastic.K0"] *= spring_factor
                corrected["distribution.non_slacked_K"] *= stress_factor
                corrected["distribution.non_slacked_eta"] *= stress_factor
                corrected["distribution.recruited_K"] *= stress_factor
                corrected["distribution.recruited_eta"] *= stress_factor
                scale_rupture_overrides(corrected, names, sigma_c_factor=stress_factor)

        exp_peak_strain = float(metrics["exp_peak_strain"])
        sim_peak_strain = float(metrics["sim_peak_strain"])
        if math.isfinite(exp_peak_strain) and math.isfinite(sim_peak_strain) and sim_peak_strain > 1.0e-12:
            strain_factor = max(exp_peak_strain / sim_peak_strain, 1.0e-12)
            peak_corrected["distribution.slack_min"] *= strain_factor
            peak_corrected["distribution.slack_max"] *= strain_factor
        if math.isfinite(stress_factor) and metrics["peak_stress_error"] > MAX_PEAK_STRESS_ERROR_FRACTION:
            keep_slack_bounds_ordered(stress_only_corrected, peak_strain)
            starts.append((f"adaptive peak stress correction after {short_source_label}", stress_only_corrected))
        keep_slack_bounds_ordered(peak_corrected, peak_strain)
        starts.append((f"adaptive peak correction after {short_source_label}", peak_corrected))
        if branch_break_count_accepted:
            return [
                (label, encoded_start_vector(base_params, names, start_overrides))
                for label, start_overrides in starts
            ]

    rupture = dict(overrides)
    if failure_late or too_few_branches_broke:
        if metrics["branch_break_count"] > 0:
            scale_rupture_overrides(
                rupture,
                names,
                k0_factor=gentle_k0_factor,
                sigma_c_factor=gentle_sigma_factor,
            )
    if failure_early:
        scale_rupture_overrides(
            rupture,
            names,
            k0_factor=early_failure_k0_factor,
            sigma_c_factor=1.6,
        )
    if peak_stress_low:
        rupture["elastic.K0"] *= 1.25
        rupture["distribution.non_slacked_K"] *= 1.25
        rupture["distribution.recruited_K"] *= 1.35
    if peak_stress_high:
        rupture["elastic.K0"] *= 0.75
        rupture["distribution.non_slacked_K"] *= 0.75
        rupture["distribution.recruited_K"] *= 0.85
    if peak_too_late:
        rupture["distribution.slack_min"] *= 0.70
        rupture["distribution.slack_max"] *= 0.85
    if peak_too_early:
        rupture["distribution.slack_min"] = max(0.0, 1.15 * rupture["distribution.slack_min"])
        rupture["distribution.slack_max"] = min(max(peak_strain, 1.0e-6), 1.10 * rupture["distribution.slack_max"])
    keep_slack_bounds_ordered(rupture, peak_strain)
    starts.append((f"adaptive rupture after {short_source_label}", rupture))

    stronger_rupture = dict(rupture)
    if metrics["branch_break_count"] > 0 and (failure_late or too_few_branches_broke):
        set_scaled_rupture_from_source(
            stronger_rupture,
            overrides,
            names,
            k0_factor=stronger_k0_factor,
            sigma_c_factor=stronger_sigma_factor,
        )
        keep_slack_bounds_ordered(stronger_rupture, peak_strain)
        starts.append((f"adaptive stronger rupture after {short_source_label}", stronger_rupture))

    complete_rupture = dict(rupture)
    if metrics["branch_break_count"] > 0 and not math.isfinite(metrics["failure_strain"]):
        set_scaled_rupture_from_source(
            complete_rupture,
            overrides,
            names,
            k0_factor=complete_k0_factor,
            sigma_c_factor=complete_sigma_factor,
        )
        keep_slack_bounds_ordered(complete_rupture, peak_strain)
        starts.append((f"adaptive complete failure after {short_source_label}", complete_rupture))

    redistributed = dict(rupture)
    if peak_too_early or peak_stress_high:
        redistributed["elastic.K0"] *= 0.50
        redistributed["distribution.non_slacked_K"] *= 0.55
        redistributed["distribution.non_slacked_eta"] *= 0.50
        redistributed["distribution.recruited_K"] = max(
            redistributed["distribution.recruited_K"],
            0.80 * peak_k / float(recruited_count),
        )
        redistributed["distribution.recruited_eta"] = max(
            redistributed["distribution.recruited_eta"],
            0.80 * peak_k * scales["time_to_peak"] / float(recruited_count),
        )
    if failure_late or too_few_branches_broke:
        if metrics["branch_break_count"] == 0:
            k0_floor = 0.25 / max(scales["time_to_peak"], 1.0e-8)
            sigma_c_ceiling = max(scales["peak_stress"] / 6.0, DEFAULT_BOUNDS["fracture.sigma_c"][0])
            transform_rupture_overrides(
                redistributed,
                names,
                "k0",
                lambda value: max(value * 50.0, k0_floor),
            )
            transform_rupture_overrides(
                redistributed,
                names,
                "sigma_c",
                lambda value: min(value * 0.50, sigma_c_ceiling),
            )
        else:
            set_scaled_rupture_from_source(
                redistributed,
                overrides,
                names,
                k0_factor=stronger_k0_factor,
                sigma_c_factor=stronger_sigma_factor,
            )
    if peak_stress_low:
        redistributed["distribution.recruited_K"] *= 1.50
        redistributed["distribution.recruited_eta"] *= 1.25
    if redistributed["distribution.slack_max"] > peak_strain:
        redistributed["distribution.slack_max"] = peak_strain
    keep_slack_bounds_ordered(redistributed, peak_strain)
    starts.append((f"adaptive redistributed branches after {short_source_label}", redistributed))

    vectors: List[tuple[str, np.ndarray]] = []
    seen = set()
    for label, start_overrides in starts:
        vector = encoded_start_vector(base_params, names, start_overrides)
        key = tuple(np.round(vector, 12))
        if key not in seen:
            vectors.append((label, vector))
            seen.add(key)
    return vectors


def fit_quality_problems(metrics: Dict[str, float]) -> List[str]:
    problems = []
    near_complete_accepted = near_complete_branch_failure_accepted(metrics)
    if metrics["branch_break_count"] == 0:
        problems.append("no branch break events occurred")
    if metrics["peak_strain_error"] > MAX_PEAK_STRAIN_ERROR_FRACTION:
        direction = "after" if metrics["peak_strain_signed_error"] > 0.0 else "before"
        problems.append(
            "simulated peak strain is "
            f"{100.0 * metrics['peak_strain_error']:.1f}% {direction} the experimental peak strain; allowed "
            f"{100.0 * MAX_PEAK_STRAIN_ERROR_FRACTION:.1f}%"
        )
    if metrics["peak_stress_error"] > MAX_PEAK_STRESS_ERROR_FRACTION:
        direction = "above" if metrics["peak_stress_signed_error"] > 0.0 else "below"
        problems.append(
            "simulated peak stress is "
            f"{100.0 * metrics['peak_stress_error']:.1f}% {direction} the experimental peak stress; allowed "
            f"{100.0 * MAX_PEAK_STRESS_ERROR_FRACTION:.1f}%"
        )
    if not math.isfinite(metrics["failure_strain"]) and not near_complete_accepted:
        problems.append(
            "complete failure was not reached "
            f"(spring broken {int(metrics['spring_branch_broken'])}/1, "
            f"Maxwell branches broken {int(metrics['maxwell_branch_break_count'])}/{int(metrics['maxwell_branch_count'])}, "
            f"total broken branch fraction {100.0 * metrics['branch_failure_fraction']:.1f}%)"
        )
    elif math.isfinite(metrics["failure_strain"]) and metrics["failure_strain_signed_error"] < -MAX_FAILURE_STRAIN_EARLY_ERROR_FRACTION:
        problems.append(
            "complete failure strain is too early "
            f"({100.0 * abs(metrics['failure_strain_signed_error']):.1f}% before peak; "
            f"allowed {100.0 * MAX_FAILURE_STRAIN_EARLY_ERROR_FRACTION:.1f}%)"
        )
    elif math.isfinite(metrics["failure_strain"]) and metrics["failure_strain_signed_error"] > MAX_FAILURE_STRAIN_LATE_ERROR_FRACTION:
        problems.append(
            "complete failure strain is too late "
            f"({100.0 * metrics['failure_strain_signed_error']:.1f}% after peak; "
            f"allowed {100.0 * MAX_FAILURE_STRAIN_LATE_ERROR_FRACTION:.1f}%)"
        )
    if (
        metrics["failure_stress_error"] > MAX_FAILURE_STRESS_ERROR_FRACTION
        and (math.isfinite(metrics["failure_stress_error"]) or not near_complete_accepted)
    ):
        problems.append(
            "stress before complete failure error "
            f"{100.0 * metrics['failure_stress_error']:.1f}% exceeds "
            f"{100.0 * MAX_FAILURE_STRESS_ERROR_FRACTION:.1f}%"
        )
    if not math.isfinite(metrics["r_squared"]) or metrics["r_squared"] <= MIN_ACCEPTED_R_SQUARED:
        problems.append(
            f"R^2 {metrics['r_squared']:.4g} is not above {MIN_ACCEPTED_R_SQUARED:.4g}"
        )
    return problems


def near_pass_fit(metrics: Dict[str, float]) -> bool:
    if not near_complete_branch_failure_accepted(metrics):
        return False
    if not math.isfinite(metrics["r_squared"]) or metrics["r_squared"] <= MIN_ACCEPTED_R_SQUARED:
        return False
    if metrics["peak_strain_error"] > MAX_PEAK_STRAIN_ERROR_FRACTION + NEAR_PASS_ERROR_MARGIN:
        return False
    if metrics["peak_stress_error"] > MAX_PEAK_STRESS_ERROR_FRACTION + NEAR_PASS_ERROR_MARGIN:
        return False
    if math.isfinite(metrics["failure_strain"]):
        if metrics["failure_strain_signed_error"] < -(
            MAX_FAILURE_STRAIN_EARLY_ERROR_FRACTION + NEAR_PASS_ERROR_MARGIN
        ):
            return False
        if metrics["failure_strain_signed_error"] > MAX_FAILURE_STRAIN_LATE_ERROR_FRACTION + NEAR_PASS_ERROR_MARGIN:
            return False
        if metrics["failure_stress_error"] > MAX_FAILURE_STRESS_ERROR_FRACTION + NEAR_PASS_ERROR_MARGIN:
            return False
    return True


def validate_fit_quality(params: ModelParameters, trace: ExperimentTrace, d_eps: float, fit_target: str) -> None:
    if fit_target != "stress":
        return
    metrics = fit_quality_metrics(params, trace, d_eps)
    problems = fit_quality_problems(metrics)
    if problems:
        raise FitQualityError("; ".join(problems))


def progress_message(message: str) -> None:
    try:
        print(message, file=sys.stderr, flush=True)
    except (OSError, ValueError):
        pass


def fit_parameters(
    *,
    base_params: ModelParameters,
    names: Sequence[str],
    trace: ExperimentTrace,
    recruited_branch_count: int,
    d_eps: float,
    max_nfev: int,
    fit_target: str,
    workers: int,
    show_progress: bool,
    l_break_targets: Sequence[float] | None = None,
    l_total_break_target: int | None = None,
    l_value: int | None = None,
    min_eval_fraction: float = STAGNATION_MIN_EVALUATION_FRACTION,
    _worker_map=None,
) -> tuple[object, ModelParameters, List[float]]:
    if not names or len(set(names)) != len(names):
        raise ValueError("Fit parameter names must be nonempty and unique")
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError("workers must be a positive integer")
    if not isinstance(max_nfev, int) or isinstance(max_nfev, bool) or max_nfev < 1:
        raise ValueError("max_nfev must be a positive integer")
    if not math.isfinite(d_eps) or d_eps <= 0:
        raise ValueError("d_eps must be finite and positive")
    arrays = [np.asarray(getattr(trace, field), dtype=float) for field in ("time", "strain", "stress")]
    if any(a.ndim != 1 or a.size != arrays[0].size or not np.all(np.isfinite(a)) for a in arrays) or arrays[0].size < 2:
        raise ValueError("A fit requires at least two matching, finite one-dimensional measurement arrays")
    if not math.isfinite(trace.strain_rate) or trace.strain_rate <= 0:
        raise ValueError("strain_rate must be finite and positive")
    if base_params.simulation.seed is None:
        raise ValueError("Fitting requires a fixed simulation seed")
    workers = min(workers, len(names))
    if workers > 1 and _worker_map is None:
        thread_variables = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
        previous = {key: os.environ.get(key) for key in thread_variables}
        try:
            for key in thread_variables:
                os.environ[key] = "1"
            # One ordered process map is reused across every start for this trace.
            with multiprocessing.get_context("spawn").Pool(workers) as pool:
                return fit_parameters(base_params=base_params, names=names, trace=trace,
                    recruited_branch_count=recruited_branch_count, d_eps=d_eps, max_nfev=max_nfev,
                    fit_target=fit_target, workers=workers, show_progress=show_progress,
                    l_break_targets=l_break_targets, l_total_break_target=l_total_break_target,
                    l_value=l_value, min_eval_fraction=min_eval_fraction, _worker_map=pool.map)
        finally:
            for key, value in previous.items():
                if value is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = value
    min_eval_fraction = float(min_eval_fraction)
    if not math.isfinite(min_eval_fraction) or min_eval_fraction < 0.0:
        raise ValueError("min_eval_fraction must be a finite nonnegative fraction")
    bounds = fit_bounds(names, trace, base_params=base_params, d_eps=d_eps)
    active_stiffness_cap = l_window_positive_slope_stiffness_cap(trace, l_value) if l_value is not None else None

    def clamp_vector_to_bounds(vector: np.ndarray) -> np.ndarray:
        return np.minimum(np.maximum(np.asarray(vector, dtype=float), bounds[:, 0]), bounds[:, 1])

    start_queue = [
        (label, clamp_vector_to_bounds(vector))
        for label, vector in optimizer_start_vectors(
            base_params,
            names,
            trace,
            recruited_branch_count,
            l_break_targets=l_break_targets,
            d_eps=d_eps,
        )
    ]
    per_start_nfev = max(1, max_nfev)
    valid_results: List[tuple[float, object, ModelParameters, List[float]]] = []
    failed_quality: List[str] = []
    seen_start_keys = {tuple(np.round(vector, 12)) for _label, vector in start_queue}
    adaptive_start_count = 0
    near_complete_continuation_count = 0
    near_pass_continuation_count = 0
    extended_near_pass_continuation_count = 0
    zero_break_adaptive_used = False
    alternates_loaded = False
    attempted_start_count = 0
    l_visible_break_target_count = (
        0 if l_break_targets is None else int(np.count_nonzero(np.isfinite(np.asarray(l_break_targets, dtype=float))))
    )

    def add_adaptive_starts(
        source_label: str,
        fitted_params: ModelParameters,
        metrics: Dict[str, float],
        hit_eval_limit: bool = False,
    ) -> None:
        nonlocal adaptive_start_count, near_complete_continuation_count, near_pass_continuation_count, extended_near_pass_continuation_count, zero_break_adaptive_used
        if fit_target != "stress":
            return
        near_complete_missing_failure = (
            not math.isfinite(metrics["failure_strain"])
            and metrics["branch_failure_fraction"] >= NEAR_COMPLETE_BRANCH_FAILURE_FRACTION
        )
        if near_complete_missing_failure:
            if near_complete_continuation_count >= MAX_NEAR_COMPLETE_CONTINUATIONS:
                return
            vector = encoded_start_vector(base_params, names, model_parameter_overrides(fitted_params))
            vector = clamp_vector_to_bounds(vector)
            key = tuple(np.round(vector, 12))
            if key not in seen_start_keys:
                seen_start_keys.add(key)
                start_queue.append((f"near-complete continuation after {source_label}", vector))
            near_complete_continuation_count += 1
            return
        if near_pass_fit(metrics):
            vector = encoded_start_vector(base_params, names, model_parameter_overrides(fitted_params))
            vector = clamp_vector_to_bounds(vector)
            if hit_eval_limit and source_label.startswith("near-pass continuation"):
                if extended_near_pass_continuation_count >= MAX_EXTENDED_NEAR_PASS_CONTINUATIONS:
                    return
                start_queue.append((f"extended near-pass continuation after {source_label}", vector))
                extended_near_pass_continuation_count += 1
                return
            if near_pass_continuation_count >= MAX_NEAR_PASS_CONTINUATIONS:
                return
            key = tuple(np.round(vector, 12))
            if key not in seen_start_keys:
                seen_start_keys.add(key)
                start_queue.append((f"near-pass continuation after {source_label}", vector))
                near_pass_continuation_count += 1
            return
        elif adaptive_start_count >= MAX_ADAPTIVE_STARTS:
            return
        branch_break_count_accepted = near_complete_branch_failure_accepted(metrics)
        peak_needs_correction = (
            metrics["peak_strain_error"] > MAX_PEAK_STRAIN_ERROR_FRACTION
            or metrics["peak_stress_error"] > MAX_PEAK_STRESS_ERROR_FRACTION
        )
        if source_label.startswith("adaptive ") and not (branch_break_count_accepted and peak_needs_correction):
            return
        if metrics["branch_break_count"] == 0:
            if zero_break_adaptive_used:
                return
            zero_break_adaptive_used = True
        new_starts = adaptive_start_vectors(
            base_params,
            names,
            trace,
            d_eps,
            recruited_branch_count,
            fitted_params,
            metrics,
            source_label,
        )
        for label, vector in new_starts:
            if adaptive_start_count >= MAX_ADAPTIVE_STARTS:
                return
            vector = clamp_vector_to_bounds(vector)
            key = tuple(np.round(vector, 12))
            if key in seen_start_keys:
                continue
            seen_start_keys.add(key)
            start_queue.append((label, vector))
            adaptive_start_count += 1

    while start_queue or (not valid_results and not alternates_loaded):
        if not start_queue:
            alternates_loaded = True
            for label, vector in alternate_start_vectors(
                base_params,
                names,
                trace,
                recruited_branch_count,
                l_break_targets=l_break_targets,
                d_eps=d_eps,
            ):
                vector = clamp_vector_to_bounds(vector)
                key = tuple(np.round(vector, 12))
                if key not in seen_start_keys:
                    seen_start_keys.add(key)
                    start_queue.append((label, vector))
            if not start_queue:
                break

        start_label, x0 = start_queue.pop(0)
        attempted_start_count += 1
        if show_progress:
            progress_message(f"Starting guess {attempted_start_count}: {start_label}")
        current_max_nfev = per_start_nfev
        if start_label.startswith("near-complete continuation"):
            current_max_nfev = max(per_start_nfev, per_start_nfev * NEAR_COMPLETE_NFEV_MULTIPLIER)
        if start_label.startswith("near-pass continuation"):
            current_max_nfev = max(per_start_nfev, per_start_nfev * NEAR_PASS_NFEV_MULTIPLIER)
        if start_label.startswith("extended near-pass continuation"):
            current_max_nfev = max(per_start_nfev, per_start_nfev * EXTENDED_NEAR_PASS_NFEV_MULTIPLIER)
        objective = FitObjective(
            base_params=base_params,
            names=names,
            trace=trace,
            d_eps=d_eps,
            max_nfev=current_max_nfev,
            recruited_branch_count=recruited_branch_count,
            fit_target=fit_target,
            show_progress=show_progress,
            l_break_targets=l_break_targets,
            l_total_break_target=l_total_break_target,
            l_value=l_value,
            active_stiffness_cap=active_stiffness_cap,
        )
        minimum_stagnation_evaluations = max(
            0,
            int(math.ceil(min_eval_fraction * float(current_max_nfev))),
            STAGNATION_MIN_EVALUATIONS_PER_PARAMETER * len(names),
        )
        stagnation_kwargs = {
            "minimum_evaluations": minimum_stagnation_evaluations,
            "evaluation_count_getter": lambda objective=objective: objective.eval_count,
        }
        if start_label.startswith("near-complete continuation"):
            stagnation = StagnationCallback(
                patience=max(
                    NEAR_COMPLETE_STAGNATION_MULTIPLIER * STAGNATION_ITERATIONS,
                    current_max_nfev // 10,
                ),
                relative_improvement=0.1 * STAGNATION_RELATIVE_IMPROVEMENT,
                **stagnation_kwargs,
            )
        elif start_label.startswith("near-pass continuation"):
            stagnation = StagnationCallback(
                patience=max(
                    NEAR_PASS_STAGNATION_MULTIPLIER * STAGNATION_ITERATIONS,
                    current_max_nfev // 10,
                ),
                relative_improvement=0.1 * STAGNATION_RELATIVE_IMPROVEMENT,
                **stagnation_kwargs,
            )
        elif start_label.startswith("extended near-pass continuation"):
            stagnation = StagnationCallback(
                patience=max(
                    EXTENDED_NEAR_PASS_STAGNATION_MULTIPLIER * STAGNATION_ITERATIONS,
                    current_max_nfev // 10,
                ),
                relative_improvement=0.1 * STAGNATION_RELATIVE_IMPROVEMENT,
                **stagnation_kwargs,
            )
        else:
            stagnation = StagnationCallback(**stagnation_kwargs)
        least_squares_kwargs = {
            "fun": objective,
            "x0": x0,
            "bounds": (bounds[:, 0], bounds[:, 1]),
            "max_nfev": current_max_nfev,
            "x_scale": "jac",
            "ftol": None,
            "xtol": np.finfo(float).eps,
            "gtol": 1.0e-15 if start_label.startswith(("near-complete continuation", "near-pass continuation", "extended near-pass continuation")) else 1.0e-12,
            "verbose": 0,
        }
        if "callback" in inspect.signature(least_squares).parameters:
            least_squares_kwargs["callback"] = stagnation
        if "workers" in inspect.signature(least_squares).parameters:
            least_squares_kwargs["workers"] = _worker_map if _worker_map is not None else workers
            if workers > 1:
                objective.progress.total = current_max_nfev
        result = least_squares(**least_squares_kwargs)
        objective.finish(float(result.cost))
        result["start_index"] = attempted_start_count
        result["start_label"] = start_label
        result["n_starts"] = attempted_start_count
        result["max_nfev_total"] = max_nfev
        result["max_nfev_per_start"] = current_max_nfev
        result["derivative_workers"] = workers
        result["stopped_for_stagnation"] = bool(stagnation.stopped)
        result["stagnation_iterations"] = int(stagnation.iterations)
        result["stagnation_min_evaluations"] = int(stagnation.minimum_evaluations)
        result["stagnation_min_evaluation_fraction"] = float(min_eval_fraction)
        fitted_values = [decode_value(name, value) for name, value in zip(names, result.x)]
        fitted_params = make_params(base_params, names, result.x, recruited_branch_count)
        if fit_target == "stress":
            metrics = fit_quality_metrics(fitted_params, trace, d_eps)
            result["fit_quality_diagnostics"] = branch_failure_diagnostics(
                metrics,
                l_total_break_target=l_total_break_target,
                visible_break_target_count=l_visible_break_target_count,
            )
            problems = fit_quality_problems(metrics)
            if problems:
                if show_progress:
                    progress_message(f"Rejected {start_label}: {'; '.join(problems)}")
                nfev_used = getattr(result, "nfev", None)
                hit_eval_limit = nfev_used is not None and int(nfev_used) >= int(current_max_nfev)
                failed_quality.append(
                    f"{start_label}: {'; '.join(problems)}; "
                    f"{branch_failure_diagnostic_text(metrics, l_total_break_target=l_total_break_target, visible_break_target_count=l_visible_break_target_count)}; "
                    f"nfev {nfev_used}/{current_max_nfev}; "
                    f"stopped_for_stagnation={bool(stagnation.stopped)}"
                )
                add_adaptive_starts(start_label, fitted_params, metrics, hit_eval_limit=hit_eval_limit)
                continue
        else:
            try:
                validate_fit_quality(fitted_params, trace, d_eps, fit_target)
            except FitQualityError as exc:
                failed_quality.append(f"{start_label}: {exc}")
                continue
        valid_results.append((float(result.cost), result, fitted_params, fitted_values))
        if show_progress:
            progress_message(f"Passed fit checks: {start_label}; cost: {float(result.cost):.6g}")

    if not valid_results:
        detail = "; ".join(failed_quality) if failed_quality else "no valid optimizer result"
        raise FitQualityError(detail)

    _, result, fitted_params, fitted_values = min(valid_results, key=lambda item: item[0])
    result["n_starts"] = attempted_start_count
    return result, fitted_params, fitted_values


def safe_folder_name(value: str) -> str:
    value = re.sub(r'[<>:"/\\|?*]+', "_", value)
    value = re.sub(r"\s+", "_", value.strip())
    value = value.strip(" .")
    return value or "trace"


def trace_output_dir(base_dir: Path, trace: ExperimentTrace) -> Path:
    return base_dir / safe_folder_name(f"{trace.exp}__sample_{trace.sample}")


def write_summary(path: Path, names: Sequence[str], values: Sequence[float], result_cost: float) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["parameter", "value"])
        for name, value in zip(names, values):
            writer.writerow([name, value])
        writer.writerow(["least_squares_cost", result_cost])


def write_predictions(path: Path, params: ModelParameters, trace: ExperimentTrace, d_eps: float, fit_target: str) -> None:
    _, _, sim = prediction_arrays(params, trace, d_eps, fit_target)
    stress_fit_gamma = np.interp(trace.strain, sim.strain, sim.gamma)
    stress_fit_branch_sum = np.interp(trace.strain, sim.strain, sim.branch_sum_stress)
    stress_fit = np.interp(trace.strain, sim.strain, sim.stress)
    stress_fit_target = stress_fit_gamma if fit_target == "gamma" else stress_fit
    elastic_bond_fraction_fit = np.interp(trace.strain, sim.strain, sim.elastic_bond_fraction)
    mean_maxwell_bond_fraction_fit = np.interp(trace.strain, sim.strain, sim.mean_maxwell_bond_fraction)
    min_maxwell_bond_fraction_fit = np.interp(trace.strain, sim.strain, sim.min_maxwell_bond_fraction)
    active_fit = np.interp(trace.strain, sim.strain, sim.active_branches)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Exp",
                "SampleNumber",
                "strain_rate",
                "time",
                "strain",
                "stress_exp",
                "stress_fit_target",
                "stress_fit_Gamma",
                "stress_fit_branch_sum",
                "stress_fit",
                "elastic_path_bond_fraction_fit",
                "mean_maxwell_branch_bond_fraction_fit",
                "min_maxwell_branch_bond_fraction_fit",
                "active_branches_fit",
            ]
        )
        for (
            t,
            eps,
            s_exp,
            s_fit,
            s_gamma,
            s_branch_sum,
            s_stress,
            elastic_bond_fraction,
            mean_maxwell_bond_fraction,
            min_maxwell_bond_fraction,
            active,
        ) in zip(
            trace.time,
            trace.strain,
            trace.stress,
            stress_fit_target,
            stress_fit_gamma,
            stress_fit_branch_sum,
            stress_fit,
            elastic_bond_fraction_fit,
            mean_maxwell_bond_fraction_fit,
            min_maxwell_bond_fraction_fit,
            active_fit,
        ):
            writer.writerow(
                [
                    trace.exp,
                    trace.sample,
                    trace.strain_rate,
                    t,
                    eps,
                    s_exp,
                    s_fit,
                    s_gamma,
                    s_branch_sum,
                    s_stress,
                    elastic_bond_fraction,
                    mean_maxwell_bond_fraction,
                    min_maxwell_bond_fraction,
                    active,
                ]
            )


def write_events(path: Path, params: ModelParameters, trace: ExperimentTrace, d_eps: float) -> None:
    model = YashSlackMaxwellFractureModel(params)
    sim = model.simulate_mean_field(trace.strain_rate, eps_max=failure_check_eps_max(trace, d_eps), d_eps=d_eps)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["branch", "type", "slack", "recruit", "break", "complete_failure_strain"])
        writer.writerow(["simulation", "complete_failure", "", "", "", complete_failure_strain(sim)])
        writer.writerow(["spring", "spring", "", "", sim.spring_break, ""])
        for index, branch in enumerate(params.branches):
            writer.writerow(
                [
                    index,
                    "maxwell",
                    branch.slack_strain,
                    sim.branch_recruit[index],
                    sim.branch_break[index],
                    "",
                ]
            )


def apply_plot_style(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.5)
    ax.spines["bottom"].set_linewidth(1.5)
    ax.tick_params(width=1.5)
    ax.legend(frameon=False)


def branch_composition_label(params: ModelParameters) -> str:
    actin = sum(branch.slack_strain <= 0.0 for branch in params.branches)
    keratin = len(params.branches) - actin
    return f"Actin: {actin}, Keratin: {keratin}, spring: 1"


def plot_raw_data(path: Path, trace: ExperimentTrace) -> None:
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.plot(trace.strain, trace.stress, ".", color="black", markersize=2, markeredgewidth=1.5, label="Exp data")
        ax.set_xlabel("Engineering strain (-)")
        ax.set_ylabel("Stress (kPa)")
        ax.set_title("Retained Experimental Data")
        ax.grid(True, alpha=0.3, linewidth=1.5)
        apply_plot_style(ax)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def limit_events_to_failure(events: np.ndarray, failure_strain: float) -> np.ndarray:
    if np.isfinite(failure_strain):
        return events[events <= failure_strain]
    return events


def add_break_lines(ax, spring_break: float, branch_break: np.ndarray, failure_strain: float = math.nan) -> None:
    break_strains = limit_events_to_failure(
        finite_events(
            np.concatenate(
                (
                    np.asarray([spring_break], dtype=float),
                    np.asarray(branch_break, dtype=float),
                )
            )
        ),
        failure_strain,
    )
    if break_strains.size == 0:
        ax.plot([], [], color="black", linestyle="--", linewidth=1.5, alpha=0.2, label="Branch broke (0)")
        return
    for idx, eps in enumerate(np.sort(break_strains)):
        ax.axvline(
            float(eps),
            color="black",
            linestyle="--",
            linewidth=1.5,
            alpha=0.2,
            label=f"Branch broke ({break_strains.size})" if idx == 0 else None,
        )


def add_recruit_lines(ax, branch_recruit: np.ndarray, failure_strain: float = math.nan) -> None:
    recruit_strains = limit_events_to_failure(finite_events(branch_recruit), failure_strain)
    if recruit_strains.size == 0:
        ax.plot([], [], color="red", linestyle="--", linewidth=1.5, alpha=0.2, label="Maxwell activation (0)")
        return
    for idx, eps in enumerate(recruit_strains):
        ax.axvline(
            float(eps),
            color="red",
            linestyle="--",
            linewidth=1.5,
            alpha=0.2,
            label=f"Maxwell activation ({recruit_strains.size})" if idx == 0 else None,
        )


def add_complete_failure_line(ax, failure_strain: float) -> None:
    if not np.isfinite(failure_strain):
        ax.plot([], [], color="blue", linestyle="-", marker="*", markersize=4, linewidth=1.5, alpha=0.2, label="Complete failure not reached")
        return
    ymin, ymax = ax.get_ylim()
    y_values = np.linspace(ymin, ymax, 9)
    ax.plot(
        np.full_like(y_values, float(failure_strain), dtype=float),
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


def plot_fit_figure(
    path: Path, params: ModelParameters, trace: ExperimentTrace,
    d_eps: float, fit_target: str, l_value: int | None = None,
) -> None:
    fitted, sim_stress, sim = prediction_arrays(params, trace, d_eps, fit_target)
    branch_count = 1 + len(params.branches)
    fit_label = f"Simulation, L={l_value}" if l_value is not None else "Simulation"
    title = f"L Study Fit, L={l_value}" if l_value is not None else "Model Fit"
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(12, 5))
        ax.plot(trace.strain, trace.stress, ".", color="black", markersize=2,
                markeredgewidth=1.5, alpha=0.55, label="Exp data")
        ax.plot(sim.strain, sim_stress, color="red", linewidth=1.5,
                label=f"{fit_label}, {branch_count} branches\n{branch_composition_label(params)}")
        failure_strain = complete_failure_strain(sim)
        add_break_lines(ax, sim.spring_break, sim.branch_break, failure_strain)
        add_recruit_lines(ax, sim.branch_recruit, failure_strain)
        add_complete_failure_line(ax, failure_strain)
        ax.set_xlabel("Engineering strain (-)")
        ax.set_ylabel("Stress (kPa)")
        ax.set_title(f"{title}, {branch_count} Branches")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def plot_fit(path: Path, params: ModelParameters, trace: ExperimentTrace, d_eps: float, fit_target: str) -> None:
    plot_fit_figure(path, params, trace, d_eps, fit_target)


def optimizer_result_record(result, names: Sequence[str], trace: ExperimentTrace, fit_target: str) -> Dict[str, object]:
    return {
                "accepted": True,
                "success": bool(result.success),
                "message": result.message,
                "cost": float(result.cost),
                "optimality": float(result.optimality),
                "nfev": int(result.nfev),
                "start_index": result.get("start_index", None),
                "start_label": result.get("start_label", None),
                "n_starts": result.get("n_starts", None),
                "max_nfev_total": result.get("max_nfev_total", None),
                "max_nfev_per_start": result.get("max_nfev_per_start", None),
                "fit_quality_diagnostics": result.get("fit_quality_diagnostics", None),
                "fit_params": list(names),
                "fit_scope": "single_trace",
                "fit_target": fit_target,
                "Exp": trace.exp,
                "SampleNumber": trace.sample,
                "strain_rate": trace.strain_rate,
                "input_processing": trace.input_processing,
    }


def write_optimizer_result(path: Path, result, names: Sequence[str], trace: ExperimentTrace, fit_target: str) -> None:
    write_json_record(path, optimizer_result_record(result, names, trace, fit_target))


def fit_failure_row(trace: ExperimentTrace, exc: BaseException, stage: str) -> Dict[str, str]:
    return {
        "Exp": trace.exp,
        "SampleNumber": trace.sample,
        "trace_id": trace.trace_id,
        "stage": stage,
        "exception_type": type(exc).__name__,
        "message": str(exc),
    }


def write_fit_failure(path: Path, trace: ExperimentTrace, exc: BaseException, stage: str) -> None:
    path.write_text(
        json.dumps(
            {
                **fit_failure_row(trace, exc, stage),
                "traceback": "".join(traceback.format_exception(type(exc), exc, exc.__traceback__)),
            },
            indent=2,
        )
    )


def write_fit_failures_csv(path: Path, rows: Sequence[Dict[str, str]]) -> None:
    if not rows:
        return
    base_fields = ["Exp", "SampleNumber", "trace_id", "stage", "exception_type", "message"]
    extra_fields = sorted({key for row in rows for key in row}.difference(base_fields))
    fieldnames = base_fields + extra_fields
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def first_crossing_abs_error(trace: ExperimentTrace, fitted_stress: np.ndarray, fraction: float) -> float:
    peak_stress = float(np.nanmax(trace.stress))
    if not np.isfinite(peak_stress) or peak_stress <= 0.0:
        return math.nan

    target_stress = fraction * peak_stress
    exp_stress = trace.stress
    for idx in range(1, exp_stress.size):
        prev_stress = float(exp_stress[idx - 1])
        next_stress = float(exp_stress[idx])
        if prev_stress <= target_stress <= next_stress:
            denom = next_stress - prev_stress
            if abs(denom) <= 1.0e-12:
                fitted_at_target = float(fitted_stress[idx])
            else:
                weight = (target_stress - prev_stress) / denom
                fitted_at_target = float(fitted_stress[idx - 1] + weight * (fitted_stress[idx] - fitted_stress[idx - 1]))
            return abs(fitted_at_target - target_stress)

    nearest_idx = int(np.nanargmin(np.abs(exp_stress - target_stress)))
    return abs(float(fitted_stress[nearest_idx]) - float(exp_stress[nearest_idx]))


def fit_error_metrics(
    params: ModelParameters,
    trace: ExperimentTrace,
    d_eps: float,
    fit_target: str,
) -> Dict[str, float | str]:
    fitted_stress, _, _ = prediction_arrays(params, trace, d_eps, fit_target)
    abs_error = np.abs(fitted_stress - trace.stress)
    peak_stress = max(float(np.nanmax(trace.stress)), 1.0e-12)
    mean_abs_error = float(np.nanmean(abs_error))
    max_abs_error = float(np.nanmax(abs_error))
    peak_abs_error = first_crossing_abs_error(trace, fitted_stress, 1.0)

    metrics: Dict[str, float | str] = {
        "Exp": trace.exp,
        "SampleNumber": trace.sample,
        "trace_id": trace.trace_id,
        "fit_target": fit_target,
        "peak_stress": peak_stress,
        "mean_abs_error": mean_abs_error,
        "mean_percent_error": 100.0 * mean_abs_error / peak_stress,
        "max_abs_error": max_abs_error,
        "max_percent_error": 100.0 * max_abs_error / peak_stress,
        "abs_error_at_peak_stress": peak_abs_error,
        "percent_error_at_peak_stress": 100.0 * peak_abs_error / peak_stress,
    }
    for fraction in ERROR_STRESS_FRACTIONS:
        percent = int(round(100.0 * fraction))
        fraction_abs_error = first_crossing_abs_error(trace, fitted_stress, fraction)
        metrics[f"abs_error_at_{percent}pct_peak_stress"] = fraction_abs_error
        metrics[f"percent_error_at_{percent}pct_peak_stress"] = 100.0 * fraction_abs_error / peak_stress
    return metrics


def fit_error_profile(
    params: ModelParameters,
    trace: ExperimentTrace,
    d_eps: float,
    fit_target: str,
) -> Dict[str, object]:
    fitted_stress, _, _ = prediction_arrays(params, trace, d_eps, fit_target)
    return {
        "Exp": trace.exp,
        "SampleNumber": trace.sample,
        "trace_id": trace.trace_id,
        "strain": trace.strain.copy(),
        "abs_error": np.abs(fitted_stress - trace.stress),
    }


def write_dataset_error_summary(path: Path, rows: Sequence[Dict[str, float | str]]) -> None:
    fieldnames = [
        "Exp",
        "SampleNumber",
        "trace_id",
        "fit_target",
        "peak_stress",
        "mean_abs_error",
        "mean_percent_error",
        "max_abs_error",
        "max_percent_error",
        "abs_error_at_peak_stress",
        "percent_error_at_peak_stress",
        "abs_error_at_30pct_peak_stress",
        "percent_error_at_30pct_peak_stress",
        "abs_error_at_50pct_peak_stress",
        "percent_error_at_50pct_peak_stress",
        "abs_error_at_75pct_peak_stress",
        "percent_error_at_75pct_peak_stress",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def plot_error_boxplot(path: Path, rows: Sequence[Dict[str, float | str]], metric: str, ylabel: str) -> None:
    present_experiments = {str(row["Exp"]) for row in rows}
    experiments = [exp for exp in EXP_ORDER if exp in present_experiments]
    experiments.extend(sorted(present_experiments.difference(EXP_ORDER)))
    values = []
    labels = []
    for exp in experiments:
        metric_values = []
        for row in rows:
            if str(row["Exp"]) != exp or metric not in row:
                continue
            try:
                value = float(row[metric])
            except (TypeError, ValueError):
                continue
            if np.isfinite(value):
                metric_values.append(value)
        if metric_values:
            labels.append(exp)
            values.append(metric_values)

    if not values:
        return

    colors = [EXP_COLORS.get(label, FALLBACK_EXP_COLOR) for label in labels]
    width = max(8.0, 0.7 * len(labels) + 4.0)
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(width, 5))
        boxplot = ax.boxplot(
            values,
            tick_labels=labels,
            patch_artist=True,
            boxprops={"linewidth": 1.5, "color": "black"},
            whiskerprops={"linewidth": 1.5, "color": "black"},
            capprops={"linewidth": 1.5, "color": "black"},
            medianprops={"linewidth": 1.5, "color": "red"},
            flierprops={"marker": "o", "markersize": 3, "markeredgecolor": "black", "markerfacecolor": "black"},
        )
        for box, color in zip(boxplot["boxes"], colors):
            box.set_facecolor(color)
            box.set_alpha(0.65)
        ax.set_xlabel("Experiment")
        ax.set_ylabel(ylabel)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(1.5)
        ax.spines["bottom"].set_linewidth(1.5)
        ax.tick_params(width=1.5)
        ax.tick_params(axis="x", rotation=45)
        legend_handles = [
            Patch(facecolor=color, edgecolor="black", linewidth=1.5, label=label, alpha=0.65)
            for label, color in zip(labels, colors)
        ]
        ax.legend(
            handles=legend_handles,
            title="Experiment",
            frameon=False,
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
        )
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def plot_single_experiment_error_by_strain(
    path: Path,
    profiles: Sequence[Dict[str, object]],
    exp: str,
    bin_count: int = 30,
) -> None:
    strain_parts = []
    error_parts = []
    for profile in profiles:
        strain = np.asarray(profile["strain"], dtype=float)
        error = np.asarray(profile["abs_error"], dtype=float)
        valid = np.isfinite(strain) & np.isfinite(error)
        if np.any(valid):
            strain_parts.append(strain[valid])
            error_parts.append(error[valid])

    if not strain_parts:
        return

    strain_all = np.concatenate(strain_parts)
    error_all = np.concatenate(error_parts)
    strain_min = float(np.nanmin(strain_all))
    strain_max = float(np.nanmax(strain_all))
    if not np.isfinite(strain_min) or not np.isfinite(strain_max):
        return
    if strain_max <= strain_min:
        strain_max = strain_min + 1.0e-12

    edges = np.linspace(strain_min, strain_max, bin_count + 1)
    x_values = []
    y_values = []
    y_errors = []
    for idx in range(bin_count):
        left = edges[idx]
        right = edges[idx + 1]
        if idx == bin_count - 1:
            in_bin = (strain_all >= left) & (strain_all <= right)
        else:
            in_bin = (strain_all >= left) & (strain_all < right)
        bin_errors = error_all[in_bin]
        bin_strain = strain_all[in_bin]
        if bin_errors.size == 0:
            continue
        x_values.append(float(np.nanmean(bin_strain)))
        y_values.append(float(np.nanmean(bin_errors)))
        y_errors.append(float(np.nanstd(bin_errors, ddof=1)) if bin_errors.size > 1 else 0.0)

    if not x_values:
        return

    color = EXP_COLORS.get(exp, FALLBACK_EXP_COLOR)
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.errorbar(
            x_values,
            y_values,
            yerr=y_errors,
            fmt="o-",
            color=color,
            ecolor=color,
            elinewidth=1.5,
            capsize=4,
            markersize=4,
            markerfacecolor=color,
            markeredgecolor=color,
            alpha=0.8,
            label=exp,
        )
        ax.set_xlabel("Engineering strain (-)")
        ax.set_ylabel("Absolute stress error (kPa)")
        ax.set_title(f"Stress Error by Strain: {exp}")
        ax.grid(True, alpha=0.3, linewidth=1.5)
        apply_plot_style(ax)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def write_dataset_error_outputs(
    output_dir: Path,
    rows: Sequence[Dict[str, float | str]],
    error_profiles: Sequence[Dict[str, object]],
) -> None:
    if not rows:
        return
    write_dataset_error_summary(output_dir / "dataset_error_summary.csv", rows)
    present_experiments = sorted({str(row["Exp"]) for row in rows})
    if len(present_experiments) == 1:
        plot_single_experiment_error_by_strain(
            output_dir / "stress_error_by_strain.png",
            error_profiles,
            present_experiments[0],
        )

    plot_error_boxplot(
        output_dir / "boxplot_mean_abs_error.png",
        rows,
        "mean_abs_error",
        "Mean absolute stress error",
    )
    plot_error_boxplot(
        output_dir / "boxplot_mean_percent_error.png",
        rows,
        "mean_percent_error",
        "Mean stress error (%)",
    )
    plot_error_boxplot(
        output_dir / "boxplot_abs_error_at_peak_stress.png",
        rows,
        "abs_error_at_peak_stress",
        "Absolute stress error at peak stress",
    )
    plot_error_boxplot(
        output_dir / "boxplot_percent_error_at_peak_stress.png",
        rows,
        "percent_error_at_peak_stress",
        "Stress error at peak stress (%)",
    )
    plot_error_boxplot(
        output_dir / "boxplot_max_abs_error.png",
        rows,
        "max_abs_error",
        "Maximum absolute stress error",
    )
    plot_error_boxplot(
        output_dir / "boxplot_max_percent_error.png",
        rows,
        "max_percent_error",
        "Maximum stress error (%)",
    )
    for fraction in ERROR_STRESS_FRACTIONS:
        percent = int(round(100.0 * fraction))
        plot_error_boxplot(
            output_dir / f"boxplot_abs_error_at_{percent}pct_peak_stress.png",
            rows,
            f"abs_error_at_{percent}pct_peak_stress",
            f"Absolute stress error at {percent}% peak stress",
        )
        plot_error_boxplot(
            output_dir / f"boxplot_percent_error_at_{percent}pct_peak_stress.png",
            rows,
            f"percent_error_at_{percent}pct_peak_stress",
            f"Stress error at {percent}% peak stress (%)",
        )


# Experimental event detection and complete fitting run.
DEFAULT_L_VALUES = (4,)
FIXED_BRANCH_COUNT = 2
RECRUITMENT_BRANCH_EXPANSION_FACTOR = 1.5

def unresolved_extra_recruitment_strain(trace, event: Dict[str, float], l_value: int) -> float:
    strain, _ = sorted_unique_curve(trace)
    if strain.size == 0:
        return float(event["strain"])

    point_index = int(round(float(event["point_number"]))) - 1
    point_index = min(max(point_index, 0), strain.size - 1)
    left_index = max(point_index - int(l_value), 0)
    event_strain = float(event["strain"])
    midpoint = 0.5 * (float(strain[left_index]) + event_strain)
    return max(L_RECRUIT_IGNORE_BEFORE_STRAIN, midpoint)

def expanded_recruitment_events(trace, l_value: int, recruitment_events: Sequence[Dict[str, float]]) -> List[Dict[str, float]]:
    detected_events = [dict(event) for event in recruitment_events]
    for event in detected_events:
        event.setdefault("source", "detected")
        event.setdefault("parent_point_number", "")
        event.setdefault("parent_strain", "")

    detected_count = len(detected_events)
    expanded_count = int(math.ceil(RECRUITMENT_BRANCH_EXPANSION_FACTOR * float(detected_count)))
    extra_count = max(0, expanded_count - detected_count)
    if extra_count == 0:
        return sorted(detected_events, key=lambda item: float(item["strain"]))

    strongest_events = sorted(
        detected_events,
        key=lambda item: float(item.get("slope_change", 0.0)),
        reverse=True,
    )[:extra_count]

    extra_events: List[Dict[str, float]] = []
    for event in strongest_events:
        extra = dict(event)
        extra["strain"] = unresolved_extra_recruitment_strain(trace, event, l_value)
        extra["source"] = "unresolved_extra"
        extra["parent_point_number"] = event.get("point_number", "")
        extra["parent_strain"] = event.get("strain", "")
        extra_events.append(extra)

    return sorted(detected_events + extra_events, key=lambda item: float(item["strain"]))
EVENT_MIN_SPACING_MEDIAN_MULTIPLIER = 3.0
RAW_STRESS_DROP_MIN_LOCAL_STRESS_FRACTION = 0.10
L_RECRUIT_IGNORE_BEFORE_STRAIN = MIN_RECRUITMENT_STRAIN
L_BREAK_IGNORE_BEFORE_STRAIN = 0.05
L_BREAK_PERSISTENCE_OFFSETS = (0, 1, 2)
L_BREAK_MIN_NEGATIVE_COUNT = 2
ANSYS_RAINBOW_COLORS = (
    "#00008b",
    "#0000ff",
    "#00aa00",
    "#ffff00",
    "#ff9900",
    "#ff0000",
    "#8b0000",
)
STUDY_METRICS = (
    ("r_squared", "R^2", "boxplot_r_squared.png"),
    ("mean_percent_error", "Mean percent error", "boxplot_mean_percent_error.png"),
    ("mean_absolute_error", "Mean absolute error", "boxplot_mean_absolute_error.png"),
    ("peak_stress_error", "Peak stress error", "boxplot_peak_stress_error.png"),
    ("max_error", "Maximum pointwise error", "boxplot_max_error.png"),
)


def parse_l_values(value: str) -> List[int]:
    values = [int(item.strip()) for item in value.split(",") if item.strip()]
    if not values:
        raise ValueError("At least one L value is required")
    if any(value <= 0 for value in values):
        raise ValueError("L values must be positive measured-point counts")
    return list(dict.fromkeys(values))


def safe_name(value: str) -> str:
    value = re.sub(r'[<>:"/\\|?*]+', "_", value)
    value = re.sub(r"\s+", "_", value.strip())
    value = value.strip(" .")
    return value or "trace"


def experiment_group(exp: str) -> str:
    parts = [part for part in str(exp).split("-") if part]
    if not parts:
        return "Unknown"
    if parts[0].lower() == "ctrl":
        return "Ctrl"
    if len(parts) >= 3:
        return "-".join(parts[:3])
    return str(exp)


def ordered_experiment_groups(rows: Sequence[Dict[str, float | str]]) -> List[str]:
    present = {str(row["ExperimentGroup"]) for row in rows}
    ordered: List[str] = []
    for exp in EXP_ORDER:
        group = experiment_group(exp)
        if group in present and group not in ordered:
            ordered.append(group)
    ordered.extend(sorted(present.difference(ordered)))
    return ordered


def sorted_unique_curve(trace) -> tuple[np.ndarray, np.ndarray]:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    finite = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[finite]
    stress = stress[finite]
    if strain.size == 0:
        return strain, stress
    order = np.argsort(strain)
    strain = strain[order]
    stress = stress[order]
    unique = np.concatenate(([True], np.diff(strain) > 1.0e-12))
    return strain[unique], stress[unique]


def slope_change_candidates(trace, l_value: int) -> List[Dict[str, float]]:
    strain, stress = sorted_unique_curve(trace)
    n_points = int(strain.size)
    l_value = int(l_value)
    if n_points < 2 * l_value + 1:
        return []

    rows: List[Dict[str, float]] = []
    for point_number in range(l_value, n_points - l_value):
        left_strain = float(strain[point_number] - strain[point_number - l_value])
        right_strain = float(strain[point_number + l_value] - strain[point_number])
        if left_strain <= 1.0e-12 or right_strain <= 1.0e-12:
            continue
        slope_before = float((stress[point_number] - stress[point_number - l_value]) / left_strain)
        slope_after = float((stress[point_number + l_value] - stress[point_number]) / right_strain)
        slope_change = slope_after - slope_before
        rows.append(
            {
                "point_number": float(point_number + 1),
                "strain": float(strain[point_number]),
                "slope_before": slope_before,
                "slope_after": slope_after,
                "slope_change": float(slope_change),
            }
        )
    return rows


def event_min_spacing(trace) -> float:
    strain = np.asarray(trace.strain, dtype=float)
    strain = strain[np.isfinite(strain)]
    if strain.size < 2:
        return 0.0
    spacing = np.abs(np.diff(strain))
    spacing = spacing[np.isfinite(spacing) & (spacing > 1.0e-12)]
    if spacing.size == 0:
        return 0.0
    median_spacing = float(np.nanmedian(spacing))
    if not math.isfinite(median_spacing) or median_spacing <= 0.0:
        return 0.0
    return EVENT_MIN_SPACING_MEDIAN_MULTIPLIER * median_spacing


def nearest_slope_change_row(candidates: Sequence[Dict[str, float]], target_strain: float) -> Dict[str, float]:
    if not candidates:
        return {}
    return min(candidates, key=lambda row: abs(float(row["strain"]) - float(target_strain)))


def detected_recruitment_strains(trace, l_value: int, d_eps: float) -> List[Dict[str, float]]:
    candidates = slope_change_candidates(trace, l_value)
    if len(candidates) < 3:
        return []

    slope_change = np.asarray([row["slope_change"] for row in candidates], dtype=float)
    strains = np.asarray([row["strain"] for row in candidates], dtype=float)
    positive_peak_positions = []
    for position in range(1, slope_change.size - 1):
        value = slope_change[position]
        if value <= 0.0:
            continue
        if value >= slope_change[position - 1] and value > slope_change[position + 1]:
            positive_peak_positions.append(position)

    if not positive_peak_positions:
        return []

    min_spacing = event_min_spacing(trace)

    selected_positions: List[int] = []
    for position in sorted(positive_peak_positions, key=lambda item: slope_change[item], reverse=True):
        event_strain = float(strains[position])
        if event_strain < L_RECRUIT_IGNORE_BEFORE_STRAIN:
            continue
        if all(abs(event_strain - float(strains[other])) >= min_spacing for other in selected_positions):
            selected_positions.append(position)

    selected_positions.sort(key=lambda item: strains[item])
    events = [dict(candidates[position]) for position in selected_positions]
    for event in events:
        event["source"] = "detected"
        event["parent_point_number"] = ""
        event["parent_strain"] = ""
    return events


def l_window_break_candidates(
    candidates: Sequence[Dict[str, float]],
    slope_change: np.ndarray,
) -> List[Dict[str, float]]:
    rows: List[Dict[str, float]] = []
    for position in range(1, slope_change.size - 1):
        value = slope_change[position]
        if value >= 0.0:
            continue
        if not (value <= slope_change[position - 1] and value < slope_change[position + 1]):
            continue
        event = dict(candidates[position])
        event["source"] = "l_slope_drop"
        event["raw_drop"] = ""
        event["strength"] = abs(float(value))
        event["source_position"] = position
        rows.append(event)
    return rows


def raw_stress_drop_candidates(
    trace,
    slope_candidates: Sequence[Dict[str, float]],
    l_value: int,
) -> List[Dict[str, float]]:
    strain = np.asarray(trace.strain, dtype=float)
    stress = np.asarray(trace.stress, dtype=float)
    valid = np.isfinite(strain) & np.isfinite(stress)
    strain = strain[valid]
    stress = stress[valid]
    if strain.size < 2:
        return []

    raw_drop = stress[:-1] - stress[1:]
    rows: List[Dict[str, float]] = []
    l_value = max(int(l_value), 0)
    for position, drop in enumerate(raw_drop):
        drop = float(drop)
        window_start = max(0, position - l_value)
        window_stop = min(stress.size, position + l_value + 1)
        local_stress = np.abs(stress[window_start:window_stop])
        local_stress = local_stress[np.isfinite(local_stress)]
        if local_stress.size == 0:
            continue
        local_stress_scale = float(np.nanmean(local_stress))
        if not math.isfinite(local_stress_scale) or local_stress_scale <= 0.0:
            continue
        min_raw_drop = RAW_STRESS_DROP_MIN_LOCAL_STRESS_FRACTION * local_stress_scale
        if drop < min_raw_drop:
            continue
        left = float(raw_drop[position - 1]) if position > 0 else -math.inf
        right = float(raw_drop[position + 1]) if position + 1 < raw_drop.size else -math.inf
        if not (drop >= left and drop > right):
            continue

        event_strain = 0.5 * (float(strain[position]) + float(strain[position + 1]))
        nearest = nearest_slope_change_row(slope_candidates, event_strain)
        rows.append(
            {
                "point_number": float(position + 1.5),
                "strain": event_strain,
                "slope_before": nearest.get("slope_before", ""),
                "slope_after": nearest.get("slope_after", ""),
                "slope_change": nearest.get("slope_change", ""),
                "source": "raw_stress_drop",
                "raw_drop": drop,
                "local_stress_scale": local_stress_scale,
                "raw_drop_fraction": drop / local_stress_scale,
                "strength": drop,
                "source_position": position,
            }
        )
    return rows


def merge_break_candidates(
    l_candidates: Sequence[Dict[str, float]],
    raw_candidates: Sequence[Dict[str, float]],
    min_spacing: float,
    max_events: int | None,
    slope_change: np.ndarray,
) -> List[Dict[str, float]]:
    if max_events is not None:
        if not isinstance(max_events, int) or isinstance(max_events, bool) or max_events < 0:
            raise ValueError("max_events must be a nonnegative integer or None")
        if max_events == 0:
            return []
    ranked: List[tuple[int, int, Dict[str, float]]] = []
    for rank, event in enumerate(sorted(raw_candidates, key=lambda item: float(item["strength"]), reverse=True)):
        ranked.append((rank, 0, dict(event)))
    for rank, event in enumerate(sorted(l_candidates, key=lambda item: float(item["strength"]), reverse=True)):
        ranked.append((rank, 1, dict(event)))

    selected: List[Dict[str, float]] = []
    for _rank, _source_order, event in sorted(ranked, key=lambda item: (item[0], item[1])):
        event_strain = float(event["strain"])
        if event_strain < L_BREAK_IGNORE_BEFORE_STRAIN:
            continue

        if event.get("source") == "l_slope_drop":
            position = int(event["source_position"])
            negative_count = sum(
                1
                for offset in L_BREAK_PERSISTENCE_OFFSETS
                if position + offset < slope_change.size and slope_change[position + offset] < 0.0
            )
            if negative_count < L_BREAK_MIN_NEGATIVE_COUNT:
                continue

        duplicate_index = None
        for selected_index, selected_event in enumerate(selected):
            if abs(event_strain - float(selected_event["strain"])) < min_spacing:
                duplicate_index = selected_index
                break
        if duplicate_index is not None:
            if event.get("source") == "raw_stress_drop" and selected[duplicate_index].get("source") != "raw_stress_drop":
                selected[duplicate_index] = event
            continue

        selected.append(event)
        if max_events is not None and len(selected) >= int(max_events):
            break

    selected.sort(key=lambda item: float(item["strain"]))
    for event in selected:
        event.pop("strength", None)
        event.pop("source_position", None)
    return selected


def detected_break_strains(trace, l_value: int, d_eps: float, max_events: int | None = None) -> List[Dict[str, float]]:
    candidates = slope_change_candidates(trace, l_value)
    if len(candidates) < 3:
        return []

    slope_change = np.asarray([row["slope_change"] for row in candidates], dtype=float)
    l_candidates = l_window_break_candidates(candidates, slope_change)
    raw_candidates = raw_stress_drop_candidates(trace, candidates, l_value)
    if not l_candidates and not raw_candidates:
        return []

    min_spacing = event_min_spacing(trace)
    return merge_break_candidates(l_candidates, raw_candidates, min_spacing, max_events, slope_change)


def params_with_recruitment_strains(base_params: ModelParameters, recruitment_strains: Sequence[float]) -> ModelParameters:
    params = copy.deepcopy(base_params)
    existing_branches = list(params.branches)
    if existing_branches:
        non_slacked_K = float(existing_branches[0].K)
        non_slacked_eta = float(existing_branches[0].eta)
        non_slacked_k0 = float(existing_branches[0].k0)
        non_slacked_sigma_c = float(existing_branches[0].sigma_c)
    else:
        non_slacked_K = 6.0
        non_slacked_eta = 20.0
        non_slacked_k0 = float(params.fracture.k0)
        non_slacked_sigma_c = float(params.fracture.sigma_c)
    recruited_existing = existing_branches[1:]
    if recruited_existing:
        recruited_K = float(np.median([branch.K for branch in recruited_existing]))
        recruited_eta = float(np.median([branch.eta for branch in recruited_existing]))
        recruited_k0 = float(np.median([branch.k0 for branch in recruited_existing]))
        recruited_sigma_c = float(np.median([branch.sigma_c for branch in recruited_existing]))
    else:
        recruited_K = 30.0
        recruited_eta = 30.0
        recruited_k0 = float(params.fracture.k0)
        recruited_sigma_c = float(params.fracture.sigma_c)

    params.branches = [
        SlackMaxwellBranch(
            K=non_slacked_K,
            eta=non_slacked_eta,
            slack_strain=0.0,
            k0=non_slacked_k0,
            sigma_c=non_slacked_sigma_c,
        )
    ]
    valid_recruitment_strains = []
    for value in recruitment_strains:
        strain = float(value)
        if math.isfinite(strain) and strain >= L_RECRUIT_IGNORE_BEFORE_STRAIN:
            valid_recruitment_strains.append(strain)
    params.branches.extend(
        SlackMaxwellBranch(
            K=recruited_K,
            eta=recruited_eta,
            slack_strain=strain,
            k0=recruited_k0,
            sigma_c=recruited_sigma_c,
        )
        for strain in sorted(valid_recruitment_strains)
    )
    return params


def write_recruitment_strains(path: Path, l_value: int, events: Sequence[Dict[str, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
            "L",
            "point_number",
            "strain",
            "slope_before",
            "slope_after",
            "slope_change",
            "source",
            "raw_drop",
            "local_stress_scale",
            "raw_drop_fraction",
            "parent_point_number",
            "parent_strain",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for event in events:
            row = {key: event.get(key, "") for key in fieldnames}
            row["L"] = int(l_value)
            writer.writerow(row)


def write_break_strains(path: Path, l_value: int, events: Sequence[Dict[str, float]]) -> None:
    write_recruitment_strains(path, l_value, events)


def branch_fit_parameter_names(branch_count: int, fit_fracture: bool) -> List[str]:
    names = ["elastic.K0"]
    maxwell_count = max(int(branch_count) - 1, 0)
    for index in range(maxwell_count):
        names.append(f"branches.{index}.K")
        names.append(f"branches.{index}.eta")
        if fit_fracture:
            names.append(f"branches.{index}.k0")
            names.append(f"branches.{index}.sigma_c")
    if fit_fracture:
        names.extend(DEFAULT_FRACTURE_FIT_PARAMETERS)
    return names


def fit_one_branch_count(
    *,
    base_params: ModelParameters,
    names: Sequence[str],
    trace,
    recruited_branch_count: int,
    d_eps: float,
    max_nfev: int,
    min_eval_fraction: float,
    fit_target: str,
    workers: int,
    show_progress: bool,
    l_break_targets: Sequence[float] | None = None,
    l_total_break_target: int | None = None,
    l_value: int | None = None,
):
    return fit_parameters(
        base_params=base_params,
        names=names,
        trace=trace,
        recruited_branch_count=recruited_branch_count,
        d_eps=d_eps,
        max_nfev=max_nfev,
        min_eval_fraction=min_eval_fraction,
        fit_target=fit_target,
        workers=workers,
        show_progress=show_progress,
        l_break_targets=l_break_targets,
        l_total_break_target=l_total_break_target,
        l_value=l_value,
    )


def prediction_arrays(params: ModelParameters, trace, d_eps: float, fit_target: str) -> tuple[np.ndarray, np.ndarray, object]:
    model = YashSlackMaxwellFractureModel(params)
    eps_max = failure_check_eps_max(trace, d_eps) if fit_target == "stress" else max(float(np.max(trace.strain)), d_eps)
    sim = model.simulate_mean_field(trace.strain_rate, eps_max=eps_max, d_eps=d_eps)
    sim_stress = sim.gamma if fit_target == "gamma" else sim.stress
    fitted = np.interp(trace.strain, sim.strain, sim_stress)
    return fitted, sim_stress, sim


def error_metrics(
    trace,
    fitted: np.ndarray,
    l_value: int,
    branch_count: int,
    recruited_branch_count: int,
    non_slacked_branch_count: int,
    detected_break_count: int,
    terminal_break_target_count: int,
    fit_time_seconds: float,
) -> Dict[str, float | str]:
    exp = trace.stress
    point_error = fitted - exp
    abs_error = np.abs(point_error)
    scale = max(float(np.nanmax(np.abs(exp))), 1.0e-12)
    mean_abs_error = float(np.nanmean(abs_error))
    peak_stress_error = float(abs(float(np.nanmax(fitted)) - float(np.nanmax(exp))))
    max_error = float(np.nanmax(abs_error))
    residual_sum_squares = float(np.nansum(np.square(point_error)))
    total_sum_squares = float(np.nansum(np.square(exp - float(np.nanmean(exp)))))
    r_squared = float("nan") if total_sum_squares <= 1.0e-24 else 1.0 - residual_sum_squares / total_sum_squares
    return {
        "Exp": trace.exp,
        "ExperimentGroup": (" | ".join(trace.metadata[name] for name in CONDITION_FIELDS if name != "Date")
                            if trace.metadata else experiment_group(trace.exp)),
        "SampleNumber": trace.sample,
        "L": int(l_value),
        "branches": int(branch_count),
        "recruited_branches": int(recruited_branch_count),
        "non_slacked_branches": int(non_slacked_branch_count),
        "detected_break_branches": int(detected_break_count),
        "terminal_break_target_branches": int(terminal_break_target_count),
        "r_squared": r_squared,
        "mean_percent_error": 100.0 * mean_abs_error / scale,
        "mean_absolute_error": mean_abs_error,
        "peak_stress_error": peak_stress_error,
        "max_error": max_error,
        "least_squares_time_seconds": float(fit_time_seconds),
    }


def plot_fit_like(path: Path, params: ModelParameters, trace, d_eps: float, fit_target: str, l_value: int, branch_count: int) -> None:
    plot_fit_figure(path, params, trace, d_eps, fit_target, l_value)


def plot_sample_overlay(path: Path, trace, simulations: Dict[int, tuple[np.ndarray, np.ndarray, int, str]]) -> None:
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(12, 5))
        ax.plot(trace.strain, trace.stress, ".", color="black", markersize=2, markeredgewidth=1.5, alpha=0.55, label="Exp data")
        color_map = LinearSegmentedColormap.from_list("ansys_rainbow", ANSYS_RAINBOW_COLORS)
        colors = color_map(np.linspace(0.0, 1.0, max(len(simulations), 1)))
        for color, (l_value, (sim_strain, sim_stress, branch_count, composition)) in zip(colors, sorted(simulations.items())):
            ax.plot(
                sim_strain, sim_stress, "-", color=color, linewidth=1.5,
                label=f"L={l_value}, {branch_count} branches\n{composition}",
            )
        ax.set_xlabel("Engineering strain (-)")
        ax.set_ylabel("Stress (kPa)")
        ax.set_title("L Study Overlay")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def plot_sample_error_overlay(path: Path, trace, predictions: Dict[int, tuple[np.ndarray, int, str]]) -> None:
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(12, 5))
        color_map = LinearSegmentedColormap.from_list("ansys_rainbow", ANSYS_RAINBOW_COLORS)
        colors = color_map(np.linspace(0.0, 1.0, max(len(predictions), 1)))
        for color, (l_value, (fitted, branch_count, composition)) in zip(colors, sorted(predictions.items())):
            abs_error = np.abs(np.asarray(fitted, dtype=float) - trace.stress)
            ax.plot(
                trace.strain, abs_error, "-", color=color, linewidth=1.5,
                label=f"L={l_value}, {branch_count} branches\n{composition}",
            )
        ax.set_xlabel("Engineering strain (-)")
        ax.set_ylabel("Absolute stress error (kPa)")
        ax.set_title("L Study Error by Strain")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(title="L value", frameon=False)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def write_metrics_csv(path: Path, rows: Sequence[Dict[str, float | str]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def plot_metric_boxplot(path: Path, rows: Sequence[Dict[str, float | str]], metric: str, ylabel: str) -> None:
    l_values = sorted({int(row["L"]) for row in rows})
    data = [
        [float(row[metric]) for row in rows if int(row["L"]) == l_value and np.isfinite(float(row[metric]))]
        for l_value in l_values
    ]
    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig, ax = plt.subplots(figsize=(10, 5))
        labels = [str(value) for value in l_values]
        try:
            box = ax.boxplot(data, tick_labels=labels, patch_artist=True, widths=0.55)
        except TypeError:
            box = ax.boxplot(data, labels=labels, patch_artist=True, widths=0.55)
        for patch in box["boxes"]:
            patch.set_facecolor("#d9d9d9")
            patch.set_edgecolor("black")
            patch.set_linewidth(1.5)
        for key in ("whiskers", "caps", "medians"):
            for artist in box[key]:
                artist.set_color("black")
                artist.set_linewidth(1.5)
        for idx, values in enumerate(data, start=1):
            if not values:
                continue
            ax.plot(np.full(len(values), idx), values, "o", color="black", markersize=3, alpha=0.55)
        ax.set_xlabel("L measured points")
        ax.set_ylabel(ylabel)
        ax.set_title(ylabel)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def plot_metric_boxplot_by_group(path: Path, rows: Sequence[Dict[str, float | str]], metric: str, ylabel: str) -> None:
    groups = ordered_experiment_groups(rows)
    l_values = sorted({int(row["L"]) for row in rows})
    if not groups or not l_values:
        return

    color_map = LinearSegmentedColormap.from_list("ansys_rainbow", ANSYS_RAINBOW_COLORS)
    colors = color_map(np.linspace(0.0, 1.0, max(len(l_values), 1)))
    group_positions = np.arange(1, len(groups) + 1, dtype=float)
    box_width = min(0.12, 0.75 / max(len(l_values), 1))
    offsets = np.linspace(-0.35, 0.35, len(l_values)) if len(l_values) > 1 else np.asarray([0.0])

    with plt.rc_context({"font.family": "Times New Roman", "font.size": 11, "lines.linewidth": 1.5}):
        fig_width = max(10.0, 1.25 * len(groups) + 5.0)
        fig, ax = plt.subplots(figsize=(fig_width, 5))
        legend_handles = []
        for l_index, l_value in enumerate(l_values):
            data = []
            positions = []
            for group_index, group in enumerate(groups):
                values = []
                for row in rows:
                    if str(row["ExperimentGroup"]) != group or int(row["L"]) != l_value:
                        continue
                    try:
                        value = float(row[metric])
                    except (TypeError, ValueError):
                        continue
                    if np.isfinite(value):
                        values.append(value)
                if values:
                    data.append(values)
                    positions.append(group_positions[group_index] + offsets[l_index])
            if not data:
                continue
            box = ax.boxplot(
                data,
                positions=positions,
                widths=box_width,
                patch_artist=True,
                manage_ticks=False,
            )
            color = colors[l_index]
            for patch in box["boxes"]:
                patch.set_facecolor(color)
                patch.set_edgecolor("black")
                patch.set_alpha(0.65)
                patch.set_linewidth(1.5)
            for key in ("whiskers", "caps", "medians"):
                for artist in box[key]:
                    artist.set_color("black")
                    artist.set_linewidth(1.5)
            legend_handles.append(plt.Line2D([0], [0], color=color, linewidth=6, label=str(l_value)))

        ax.set_xticks(group_positions)
        ax.set_xticklabels(groups, rotation=45, ha="right")
        ax.set_xlabel("Experiment group")
        ax.set_ylabel(ylabel)
        ax.set_title(f"{ylabel} by Experiment Group")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if legend_handles:
            ax.legend(handles=legend_handles, title="L measured points", frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5))
        fig.tight_layout()
        fig.savefig(path, dpi=200)
        plt.close(fig)


def write_all_boxplots(output_dir: Path, rows: Sequence[Dict[str, float | str]]) -> None:
    for metric, ylabel, filename in STUDY_METRICS:
        plot_metric_boxplot(output_dir / filename, rows, metric, ylabel)
        plot_metric_boxplot_by_group(
            output_dir / filename.replace(".png", "_by_experiment_group.png"),
            rows,
            metric,
            ylabel,
        )

    groups_dir = output_dir / "experiment_groups"
    for group in ordered_experiment_groups(rows):
        group_rows = [row for row in rows if str(row["ExperimentGroup"]) == group]
        group_dir = groups_dir / safe_name(group)
        group_dir.mkdir(parents=True, exist_ok=True)
        write_metrics_csv(group_dir / "discretization_error_summary.csv", group_rows)
        for metric, ylabel, filename in STUDY_METRICS:
            plot_metric_boxplot(group_dir / filename, group_rows, metric, ylabel)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Fit the curve-driven L-study spring-Maxwell rupture model.")
    parser.add_argument("csv", nargs="?", type=Path, help="Optional input CSV; opens a file picker when omitted")
    parser.add_argument("--output-dir", type=Path, default=None, help="Output directory; opens a folder picker when omitted")
    parser.add_argument("--config", type=Path, default=None, help="Optional starting JSON parameter file")
    parser.add_argument(
        "--L-values",
        dest="l_values",
        default=",".join(str(value) for value in DEFAULT_L_VALUES),
        help="Comma-separated L values. L is the number of measured points before and after the checked point.",
    )
    parser.add_argument("--nucleus-distance-um", type=float, default=20.0, help="Nucleus-to-nucleus distance")
    parser.add_argument("--d-eps", type=float, default=0.002, help="Simulation strain step used during fitting")
    parser.add_argument("--max-nfev", type=int, default=300, help="Maximum evaluations per initial starting guess; original continuations can use larger budgets")
    parser.add_argument(
        "--min_eval",
        "--min-eval",
        dest="min_eval",
        type=float,
        default=DEFAULT_STAGNATION_MIN_EVALUATION_PERCENT,
        help="Minimum percent of max-nfev used before stagnation stopping can stop a starting guess",
    )
    parser.add_argument("--max-traces", type=int, default=None, help="Fit only the first N cleaned traces")
    parser.add_argument("--only-exp", default=None, help="Fit only this exact Exp value")
    parser.add_argument("--only-sample-number", default=None, help="Fit only this exact SampleNumber value")
    parser.add_argument("--fit-target", choices=["gamma", "stress"], default="stress", help="Fit target")
    parser.add_argument("--no-zero-stress", action="store_true", help="Do not subtract the first stress value")
    parser.add_argument("--no-clip-to-peak", action="store_true", help="Fit the full curve instead of clipping after peak stress")
    fracture = parser.add_mutually_exclusive_group()
    fracture.add_argument("--fit-fracture", action="store_true", help="Fit rupture parameters; already the default for stress fits")
    fracture.add_argument("--no-fit-fracture", action="store_true", help="Hold k0 and sigma_c fixed when fitting stress")
    return parser


def main(argv: Iterable[str] | None = None) -> None:
    import sys

    raw_argv = list(sys.argv[1:] if argv is None else argv)
    parser = build_arg_parser()
    args = parser.parse_args(raw_argv)
    try:
        min_eval_fraction = min_eval_percent_to_fraction(args.min_eval)
    except ValueError as exc:
        parser.error(str(exc))
    if args.fit_fracture and args.fit_target != "stress":
        parser.error("--fit-fracture requires --fit-target stress")
    if not math.isfinite(args.d_eps) or args.d_eps <= 0:
        parser.error("--d-eps must be finite and positive")
    if not math.isfinite(args.nucleus_distance_um) or args.nucleus_distance_um <= 0:
        parser.error("--nucleus-distance-um must be finite and positive")
    if args.max_nfev < 1:
        parser.error("--max-nfev must be positive")
    if args.max_traces is not None and args.max_traces < 1:
        parser.error("--max-traces must be positive")
    try:
        l_values = parse_l_values(args.l_values)
    except ValueError as exc:
        parser.error(str(exc))
    gui_selection = args.csv is None or not arg_was_given(raw_argv, "--output-dir")
    print("Starting event-based fitter.", file=sys.stderr, flush=True)
    if args.csv is None:
        print("Waiting for input CSV selection in the file picker.", file=sys.stderr, flush=True)
        args.csv = choose_file("Choose experiment CSV", [("CSV files", "*.csv"), ("All files", "*.*")])
    print(f"Input CSV: {args.csv}", file=sys.stderr, flush=True)
    if not arg_was_given(raw_argv, "--output-dir"):
        print("Waiting for output-folder selection in the folder picker; fitting has not started.", file=sys.stderr, flush=True)
        args.output_dir = choose_folder("Choose fit output folder")
    print(f"Preparing output folder: {args.output_dir}", file=sys.stderr, flush=True)
    print(f"Fit outputs: {args.output_dir}", file=sys.stderr, flush=True)
    base_params = (
        load_params_from_json(args.config, build_default_branches=False)
        if args.config else ModelParameters(branches=[])
    )
    fit_fracture = args.fit_target == "stress" and not args.no_fit_fracture

    traces = read_experiment_csv(
        path=args.csv,
        nucleus_distance_um=args.nucleus_distance_um,
        zero_stress=not args.no_zero_stress,
        clip_to_peak=not args.no_clip_to_peak,
        only_exp=args.only_exp,
        only_sample_number=args.only_sample_number,
        max_traces=args.max_traces,
        show_progress=True,
    )

    if gui_selection:
        print("Waiting for experiment and optional video-filter selections; fitting has not started.", file=sys.stderr, flush=True)

        def read_more(path):
            return read_experiment_csv(path, args.nucleus_distance_um, not args.no_zero_stress,
                                       not args.no_clip_to_peak, args.only_exp, args.only_sample_number,
                                       args.max_traces, True)

        traces, selection, audit = choose_experiment_traces(list(traces), read_more)
    else:
        traces, audit = select_experiment_traces(traces)
        selection = {"mode": "explicit_paths", "video_filter_enabled": False, "conditions": {}, "workbook": None}

    args.output_dir.mkdir(parents=True, exist_ok=True)
    run_record = write_selection_audit(args.output_dir, selection, audit, traces)
    all_rows: List[Dict[str, float | str]] = []
    failure_rows: List[Dict[str, str]] = []
    error_rows_by_l: Dict[int, List[Dict[str, float | str]]] = {value: [] for value in l_values}
    error_profiles_by_l: Dict[int, List[Dict[str, object]]] = {value: [] for value in l_values}
    print(f"Running event-based L optimization study for {len(traces)} trace(s)")
    print(f"L values: {', '.join(str(value) for value in l_values)}")
    workers = optimizer_worker_count()
    print(f"Optimizer workers: {workers}")
    run_record["settings"] = {
        "input_csv": args.csv,
        "L_values": l_values, "fit_target": args.fit_target, "fit_fracture": fit_fracture,
        "d_eps": args.d_eps, "max_nfev": args.max_nfev, "min_eval_fraction": min_eval_fraction,
        "nucleus_distance_um": args.nucleus_distance_um,
        "zero_stress": not args.no_zero_stress, "clip_to_peak": not args.no_clip_to_peak,
        "optimizer_workers": workers, "config": args.config,
    }

    def checkpoint_run() -> None:
        records = run_record["fits"]
        run_record["summary"] = {
            "selected_traces": len(traces), "requested_fits": len(traces) * len(l_values),
            "accepted": sum(item.get("accepted") is True for item in records),
            "rejected": sum(item["status"] == "rejected" for item in records),
            "errors": sum(item["status"] in ("error", "export_error") for item in records),
        }
        try:
            write_json_record(args.output_dir / "run.json", run_record)
        except OSError as exc:
            progress_message(f"Could not update run progress; fitting continues: {exc}")

    checkpoint_run()

    outer_progress = ProgressBar("All traces", len(traces), True)
    for trace_index, trace in enumerate(traces, start=1):
        sample_dir = trace_output_dir(args.output_dir, trace)
        sample_dir.mkdir(parents=True, exist_ok=True)
        sample_rows: List[Dict[str, float | str]] = []
        sample_failure_rows: List[Dict[str, str]] = []
        sample_predictions: Dict[int, tuple[np.ndarray, int, str]] = {}
        sample_simulations: Dict[int, tuple[np.ndarray, np.ndarray, int, str]] = {}
        print(f"Trace {trace_index}/{len(traces)}: {trace.trace_id}", flush=True)

        for l_value in l_values:
            detected_recruitments = detected_recruitment_strains(trace, l_value, args.d_eps)
            recruitment_events = expanded_recruitment_events(trace, l_value, detected_recruitments)
            recruitment_strains = [float(event["strain"]) for event in recruitment_events]
            recruited_branch_count = len(recruitment_strains)
            non_slacked_branch_count = 1
            branch_count = 1 + non_slacked_branch_count + recruited_branch_count
            break_events = detected_break_strains(trace, l_value, args.d_eps, max_events=branch_count)
            break_strains = [float(event["strain"]) for event in break_events]
            terminal_break_target_count = max(0, branch_count - len(break_strains))
            l_dir = sample_dir if len(l_values) == 1 else sample_dir / f"L_{l_value}"
            l_dir.mkdir(parents=True, exist_ok=True)
            write_recruitment_strains(l_dir / "detected_recruitment_strains.csv", l_value, detected_recruitments)
            write_break_strains(l_dir / "detected_break_strains.csv", l_value, break_events)
            branch_counts = {
                "L": l_value,
                "spring_branches": 1,
                "detected_recruitments": len(detected_recruitments),
                "slack_maxwell_branches": recruited_branch_count,
                "detected_break_targets": len(break_strains),
                "non_slacked_maxwell_branches": non_slacked_branch_count,
                "additional_non_slacked_maxwell_branches": non_slacked_branch_count - 1,
                "total_breakable_paths": branch_count,
                "unresolved_terminal_breaks": terminal_break_target_count,
                "counting_rule": "slack = ceil(1.5 * detected recruitments); one initially active Maxwell plus one spring",
                "interpretation": "Historical L-study curve-driven allocation; no intensity weighting",
            }
            fit_record = {
                "status": "fitting", "accepted": False,
                "Exp": trace.exp, "SampleNumber": trace.sample, "trace_id": trace.trace_id,
                "strain_rate": trace.strain_rate, "fit_target": args.fit_target,
                "input_processing": trace.input_processing,
                "branch_counts": branch_counts,
                "detected_events": {"recruitments": detected_recruitments,
                                    "model_recruitments": recruitment_events, "breaks": break_events},
                "simulation_grid": {
                    "d_eps": args.d_eps,
                    "eps_max": failure_check_eps_max(trace, args.d_eps) if args.fit_target == "stress" else max(float(np.max(trace.strain)), args.d_eps),
                },
            }
            write_fit_record(l_dir / "fit.json", fit_record)
            run_entry = {
                "trace_id": trace.trace_id, "L": l_value, "status": "fitting", "accepted": False,
                "record": (l_dir / "fit.json").relative_to(args.output_dir).as_posix(),
            }
            run_record["fits"].append(run_entry)
            checkpoint_run()
            print(
                f"L={l_value}: 1 spring, Actin: {non_slacked_branch_count}, "
                f"Keratin: {recruited_branch_count}; {len(break_strains)} detected break targets; "
                f"{branch_count} total breakable paths",
                flush=True,
            )
            start = time.time()
            fitted_params = None
            try:
                l_base_params = params_with_recruitment_strains(
                    base_params, recruitment_strains
                )
                names = branch_fit_parameter_names(branch_count, fit_fracture)
                validate_fit_names(l_base_params, names)
                if l_value == l_values[0]:
                    plot_raw_data(sample_dir / "raw_data_plot.png", trace)
                result, fitted_params, fitted_values = fit_one_branch_count(
                    base_params=l_base_params,
                    names=names,
                    trace=trace,
                    recruited_branch_count=recruited_branch_count,
                    d_eps=args.d_eps,
                    max_nfev=args.max_nfev,
                    min_eval_fraction=min_eval_fraction,
                    fit_target=args.fit_target,
                    workers=workers,
                    show_progress=True,
                    l_break_targets=break_strains,
                    l_total_break_target=branch_count,
                    l_value=l_value,
                )
                fit_record["accepted"] = True
                fit_record["parameter_file_simulation"] = asdict(fitted_params.simulation)
                fitted_params.simulation.d_eps = fit_record["simulation_grid"]["d_eps"]
                fitted_params.simulation.eps_max = fit_record["simulation_grid"]["eps_max"]
                elapsed = time.time() - start
                fitted, sim_stress, sim = prediction_arrays(fitted_params, trace, args.d_eps, args.fit_target)
                row = error_metrics(
                    trace,
                    fitted,
                    l_value,
                    branch_count,
                    recruited_branch_count,
                    non_slacked_branch_count,
                    len(break_strains),
                    terminal_break_target_count,
                    elapsed,
                )
                composition = branch_composition_label(fitted_params)
                optimizer_record = optimizer_result_record(result, names, trace, args.fit_target)
                context_fields = {"accepted", "fit_scope", "fit_target", "Exp", "SampleNumber", "strain_rate", "input_processing"}
                fit_record["optimizer"] = {key: value for key, value in optimizer_record.items() if key not in context_fields}
                fit_record["metrics"] = row
                fit_record["accepted"] = True
                fit_record["status"] = "accepted"
                write_fit_record(l_dir / "fit.json", fit_record, fitted_params)
                write_summary(l_dir / "fit_summary.csv", names, fitted_values, float(result.cost))
                write_predictions(l_dir / "fit_predictions.csv", fitted_params, trace, args.d_eps, args.fit_target)
                write_events(l_dir / "events.csv", fitted_params, trace, args.d_eps)
                plot_fit_like(l_dir / "fit_plot.png", fitted_params, trace, args.d_eps, args.fit_target, l_value, branch_count)
                error_row = fit_error_metrics(fitted_params, trace, args.d_eps, args.fit_target)
                error_profile = fit_error_profile(fitted_params, trace, args.d_eps, args.fit_target)
                fit_record["stress_error_metrics"] = error_row
                fit_record["status"] = "accepted"
                write_fit_record(l_dir / "fit.json", fit_record, fitted_params)
                sample_rows.append(row)
                all_rows.append(row)
                sample_predictions[l_value] = (fitted, branch_count, composition)
                sample_simulations[l_value] = (sim.strain, sim_stress, branch_count, composition)
                error_rows_by_l[l_value].append(error_row)
                error_profiles_by_l[l_value].append(error_profile)
                run_entry.update(status="accepted", accepted=True)
            except Exception as exc:
                failure = fit_failure_row(trace, exc, f"L_{l_value}_branches_{branch_count}")
                failure["L"] = str(l_value)
                failure["branches"] = str(branch_count)
                failure["recruited_branches"] = str(recruited_branch_count)
                failure["non_slacked_branches"] = str(non_slacked_branch_count)
                failure_rows.append(failure)
                sample_failure_rows.append(failure)
                status = "export_error" if fitted_params is not None else ("rejected" if isinstance(exc, FitQualityError) else "error")
                fit_record.update(
                    status=status,
                    failure={**failure, "traceback": "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))},
                )
                write_fit_record(l_dir / "fit.json", fit_record, fitted_params)
                run_entry.update(status=status, accepted=fit_record["accepted"])
                write_fit_failures_csv(args.output_dir / "failed_fits.csv", failure_rows)
                print(
                    f"FAILED {trace.trace_id}, L={l_value}, branches={branch_count}: {type(exc).__name__}: {exc}. Continuing.",
                    flush=True,
                )
            checkpoint_run()

        if len(l_values) > 1:
            write_metrics_csv(sample_dir / "L_optimization_errors.csv", sample_rows)
        if sample_predictions:
            plot_sample_overlay(sample_dir / "L_optimization_overlay.png", trace, sample_simulations)
            plot_sample_error_overlay(sample_dir / "L_optimization_error_by_strain.png", trace, sample_predictions)
        outer_progress.update(trace_index, detail=trace.trace_id)

    outer_progress.finish(detail="done")
    write_metrics_csv(args.output_dir / "study_summary.csv", all_rows)
    if all_rows:
        if len(l_values) > 1:
            write_all_boxplots(args.output_dir, all_rows)
        else:
            for metric, ylabel, filename in STUDY_METRICS:
                if metric not in ("mean_absolute_error", "mean_percent_error"):
                    plot_error_boxplot(args.output_dir / filename, all_rows, metric, ylabel)
    for l_value in l_values:
        # Keep the previous fitter's diagnostics separate when comparing several L values.
        error_dir = args.output_dir if len(l_values) == 1 else args.output_dir / f"L_{l_value}"
        if error_rows_by_l[l_value]:
            error_dir.mkdir(parents=True, exist_ok=True)
            write_dataset_error_outputs(error_dir, error_rows_by_l[l_value], error_profiles_by_l[l_value])
    write_fit_failures_csv(args.output_dir / "failed_fits.csv", failure_rows)
    run_record["status"] = "complete"
    checkpoint_run()
    print(f"Wrote fit outputs under {args.output_dir}")
    if failure_rows:
        print(f"Recorded {len(failure_rows)} rejected or failed fit(s); see {args.output_dir / 'failed_fits.csv'}")


if __name__ == "__main__":
    main()
