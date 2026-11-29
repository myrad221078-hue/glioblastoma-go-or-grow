"""
payoff.py -- line-for-line Python port of Get_Payoff.java plus the neighborhood
payoff sums from Tumor_Cell.Step(), so the game itself can be plotted analytically.
Keep the constants in sync with the Java if you change them there.
"""
import numpy as np

PAYOFF_KM_O2 = 0.6               # Get_Payoff.PAYOFF_KM_O2 (was Tumor_Model.KM_O2 = 0.05 before fix 3)
OX_met, GLY_met = 640.0, 400.0
c_baseline = 15.0
GROW_GO_COOPERATION_BONUS = 0.3
GO_COMPETITION_PENALTY_SCALE = 1.5
GO_TRAPPED_PENALTY_SCALE = 2.0
OXY_SIGMOID_STEEPNESS = 5.0
OXY_SIGMOID_MIDPOINT = 0.4
OXY_SCORE_FLOOR, OXY_SCORE_CEILING = 0.10, 0.80
PAYOFF_SELECTION_STRENGTH = 0.01  # Tumor_Model.PAYOFF_SELECTION_STRENGTH


def oxygen_multiplier(o2): return o2 / (o2 + PAYOFF_KM_O2)


def oxy_score(o2):
    x = np.clip(o2, 0, 1)
    raw = 1 / (1 + np.exp(-OXY_SIGMOID_STEEPNESS * (x - OXY_SIGMOID_MIDPOINT)))
    return OXY_SCORE_FLOOR + (OXY_SCORE_CEILING - OXY_SCORE_FLOOR) * raw


def hyp_score(o2): return 1 - oxy_score(o2)


def baseline(o2): return oxygen_multiplier(o2) * oxy_score(o2) * OX_met + hyp_score(o2) * GLY_met


def grow_grow(o2):
    return oxygen_multiplier(o2) * (oxygen_multiplier(o2) * oxy_score(o2) * OX_met) + hyp_score(o2) * GLY_met


def grow_go(o2): return baseline(o2) * (1 + GROW_GO_COOPERATION_BONUS * oxygen_multiplier(o2))


def go_go(o2): return grow_grow(o2) - c_baseline * GO_COMPETITION_PENALTY_SCALE


def go_grow(o2): return baseline(o2) - c_baseline * (1 + GO_TRAPPED_PENALTY_SCALE * oxygen_multiplier(o2))


def go_alone(o2): return baseline(o2) - c_baseline


def grow_alone(o2): return baseline(o2)


def neighborhood_payoffs(o2, frac_go, occupancy):
    """Expected payoff to a Go and to a Grow focal cell whose Moore neighborhood is
    `occupancy` full, with `frac_go` of the occupied neighbors being Go cells.
    Mirrors payoffAsGo / payoffAsGrow in Tumor_Cell.Step() (crowdPenalty = occupancy)."""
    crowd = occupancy
    go_f, grow_f, empty_f = occupancy * frac_go, occupancy * (1 - frac_go), 1 - occupancy
    p_go = grow_f * go_grow(o2) + go_f * go_go(o2) * (1 - crowd) + empty_f * go_alone(o2)
    p_grow = grow_f * grow_grow(o2) * (1 - crowd) + go_f * grow_go(o2) + empty_f * grow_alone(o2)
    return p_go, p_grow


def prob_switch_to_go(o2, frac_go, occupancy, beta=PAYOFF_SELECTION_STRENGTH):
    """Fermi / pairwise-comparison rule used in the model (Traulsen et al. 2006)."""
    p_go, p_grow = neighborhood_payoffs(o2, frac_go, occupancy)
    return 1 / (1 + np.exp(-beta * (p_go - p_grow)))


# ---------------------------------------------------------------------------
# Game-theory helpers used by the "game" figures
# ---------------------------------------------------------------------------
PHENOTYPE_SWITCH_COMMITMENT = 5   # Tumor_Model.PHENOTYPE_SWITCH_COMMITMENT


def delta(o2, frac_go, occupancy):
    """Payoff advantage of Go over Grow, pi_Go - pi_Grow."""
    p_go, p_grow = neighborhood_payoffs(o2, frac_go, occupancy)
    return p_go - p_grow


def game_type(o2, occupancy):
    """Classify the effective 2-strategy game from the sign of the Go advantage when Go is
    rare (x->0) and when Go is common (x->1). Returns an int code:
        0 Grow dominates   (Go never pays)
        1 Stable mix       (Go pays when rare, not when common -- Hawk-Dove / snowdrift)
        2 Bistable         (whichever is common wins -- coordination / stag hunt)
        3 Go dominates     (Go always pays)"""
    d0 = delta(o2, 0.0, occupancy)
    d1 = delta(o2, 1.0, occupancy)
    return np.select([(d0 <= 0) & (d1 <= 0), (d0 > 0) & (d1 <= 0), (d0 <= 0) & (d1 > 0)], [0, 1, 2], 3)


def replicator_rhs(x, o2, occupancy):
    """Replicator equation dx/dt = x (1-x) (pi_Go - pi_Grow)."""
    return x * (1 - x) * delta(o2, x, occupancy)


def meanfield_fixed_point(o2, occupancy, beta=PAYOFF_SELECTION_STRENGTH, k=PHENOTYPE_SWITCH_COMMITMENT):
    """Stationary Go share under the ABM's own update rule: each step a cell draws Go with
    Fermi probability p(x); a switch commits after k consecutive draws in the same
    direction. Mean-field: x* = p^k / (p^k + (1-p)^k), solved self-consistently."""
    from scipy.optimize import brentq

    def f(x):
        p = prob_switch_to_go(o2, x, occupancy, beta)
        return x - p ** k / (p ** k + (1 - p) ** k)
    return brentq(f, 1e-9, 1 - 1e-9)
