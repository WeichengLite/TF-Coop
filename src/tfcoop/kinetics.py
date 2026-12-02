"""Effective recruitment and mature RNA dynamics in arbitrary units."""
import numpy as np
from scipy.integrate import solve_ivp


def simulate(time, activity, baseline=0.2, amplitude=2.0, degradation=0.6,
             recruitment=None, initial=0.0):
    time, activity = map(lambda x: np.asarray(x, dtype=float), (time, activity))
    parameters = [baseline, amplitude, degradation, initial]
    if recruitment is not None:
        parameters.append(recruitment)
    if (time.ndim != 1 or len(time) < 2 or activity.shape != time.shape
            or not np.isfinite(np.r_[time, activity, parameters]).all()
            or np.any(np.diff(time) <= 0) or (activity < 0).any() or min(parameters) < 0):
        raise ValueError("Expected increasing times and finite nonnegative activities and rates.")

    def derivative(t, state):
        drive = np.interp(t, time, activity)
        effective = drive if recruitment is None else state[1]
        rna_change = baseline + amplitude * effective - degradation * state[0]
        return [rna_change] if recruitment is None else [rna_change, recruitment * (drive - effective)]

    y0 = [initial] if recruitment is None else [initial, activity[0]]
    result = solve_ivp(derivative, (time[0], time[-1]), y0, t_eval=time, rtol=1e-7, atol=1e-9)
    if not result.success:
        raise ValueError(result.message)
    effective = activity if recruitment is None else result.y[1]
    return {"mature_rna": result.y[0], "effective_activity": effective,
            "transcription_rate": baseline + amplitude * effective}
