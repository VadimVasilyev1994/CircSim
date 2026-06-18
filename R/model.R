# =============================================================================
# Relogio Circadian Clock Model — core definitions
# =============================================================================
#
# 19-species model of the mammalian circadian TTFL (Relogio et al. 2011).
# Stoichiometry matrix, default parameters, transition-rate functions and
# initial conditions, shared by the deterministic (ODE) and stochastic (SSA)
# simulators. See relogio_species_names() for the state-variable ordering.
# =============================================================================


#' Stoichiometry matrix for the Relogio model
#'
#' The 19 x 44 stoichiometry (state-change) matrix mapping the 44 reactions to
#' their effect on the 19 state variables. Row order matches
#' [relogio_species_names()].
#'
#' @return An integer matrix with 19 rows (species) and 44 columns (reactions).
#' @export
#' @examples
#' dim(relogio_stoichiometry())  # 19 x 44
relogio_stoichiometry <- function() {
  matrix(
    c(
      1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      -1,  1,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  1, -1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  1,  1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0, -1,  0,  0, -1,  1,  0, -1,  0,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0, -1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0, -1,  0,  0,  1,  0,  0,  0,  0,  0,  0, -1,  0,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0, -1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0, -1,  1,  0,  0,  0,  0,  0,  0,  0,  0, -1,  0,  0,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,
      0,  0,  0,  0,  0,  0,  0,  0,  0, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1
    ),
    ncol = 44, byrow = TRUE
  )
}


#' Default initial conditions for the Relogio model
#'
#' Values represent a point near the limit cycle. By default they are scaled by
#' `omega` and discretized to integer molecule counts (for stochastic
#' simulation). Set `discretize = FALSE` to obtain continuous concentrations for
#' deterministic ODE integration.
#'
#' @param omega System size parameter (default 500).
#' @param discretize Logical; if `TRUE` (default) values are rounded to integer
#'   molecule counts. Set `FALSE` for continuous ODE initial conditions.
#'
#' @return A length-19 numeric (or integer) vector of initial state values.
#' @export
#' @examples
#' relogio_initial_state(omega = 500)                    # integer counts
#' relogio_initial_state(omega = 1, discretize = FALSE)  # concentrations
relogio_initial_state <- function(omega = 500, discretize = TRUE) {
  base <- c(
    1.5360, 1.1402, 0.3736, 0.0297, 2.8532, 5.7143, 1.8117, 5.8125,
    1.5155, 4.8759, 0.4511, 3.9855, 0.2163, 0.2182, 0.5941, 0.6242,
    0.7811, 8.4727, 0.5890
  ) * omega
  out <- if (discretize) as.integer(round(base)) else base
  stats::setNames(out, relogio_species_names())
}


#' Default parameter set for the Relogio model
#'
#' Constructs the full named parameter list. Michaelis constants, maximum
#' transcription rates and bimolecular association constants are scaled by
#' `omega` so that, together with an `omega`-scaled state, reaction propensities
#' scale linearly with system size. Use `omega = 1` for concentration units
#' (deterministic) and a larger `omega` (e.g. 500) for molecule counts
#' (stochastic).
#'
#' @param omega System size parameter (scales Michaelis constants, maximum
#'   rates and bimolecular constants). Default 500.
#' @param V5max Bmal transcription strength, controlling clock quality:
#'   `1` = good, `0.6` = average, `0.1` = bad. Default 1.
#' @param d_y1_override If not `NULL`, overrides the Per mRNA degradation rate
#'   (default `NULL` uses the standard value 0.3).
#'
#' @return A named list of model parameters.
#' @export
#' @examples
#' p <- relogio_params(omega = 1, V5max = 0.6)
#' p$V_5max
relogio_params <- function(omega = 500, V5max = 1, d_y1_override = NULL) {
  per_deg <- d_y1_override %||% 0.3
  list(
    # Hill coefficients — activation
    aa = 12, b = 5,                          # Per
    d  = 12, e = 6,                          # Cry
    g  = 5,  v = 6,                          # Rev-Erb
    h  = 5,  p = 6,                          # Ror
    i  = 12, n = 2,                          # Bmal

    # Hill coefficients — inhibition
    c  = 7,                                  # Per
    f  = 4, f1 = 1,                          # Cry
    w  = 2,                                  # Rev-Erb
    q  = 3,                                  # Ror
    m  = 5,                                  # Bmal

    # Basal transcription offsets
    y_10 = 0, y_20 = 0, y_30 = 0, y_40 = 0, y_50 = 0,

    # Degradation — cytoplasmic proteins
    d_z1 = 0.23, d_z2 = 0.25, d_z3 = 0.6, d_z4 = 0.2,
    d_z5 = 0.2,  d_z6 = 0.31, d_z7 = 0.3, d_z8 = 0.73,

    # Degradation — mRNAs
    d_y1 = per_deg, d_y2 = 0.2, d_y3 = 2, d_y4 = 0.2, d_y5 = 1.6,

    # Degradation — nuclear proteins
    d_x1 = 0.08, d_x2 = 0.06, d_x3 = 0.09,
    d_x5 = 0.17, d_x6 = 0.12, d_x7 = 0.15,

    # Complex formation / dissociation
    kf_x1 = 2.3,       kd_x1 = 0.01,
    kf_z4 = 1 / omega, kd_z4 = 1,
    kf_z5 = 1 / omega, kd_z5 = 1,

    # Nuclear import / export
    ki_z4 = 0.2, ki_z5 = 0.1, ki_z6 = 0.5,
    ki_z7 = 0.1, ki_z8 = 0.1,
    ke_x2 = 0.02, ke_x3 = 0.02,

    # Phosphorylation
    kph_z2  = 2,
    kd_phz3 = 0.05,

    # Translation rates
    k_p1 = 0.4, k_p2 = 0.26, k_p3 = 0.37, k_p4 = 0.76, k_p5 = 1.21,

    # Michaelis constants (omega-scaled)
    k_t1  = 3    * omega, k_i1  = 0.9  * omega,
    k_t2  = 2.4  * omega, k_i2  = 0.7  * omega, k_i21 = 5.2 * omega,
    k_t3  = 2.07 * omega, k_i3  = 3.3  * omega,
    k_t4  = 0.9  * omega, k_i4  = 0.4  * omega,
    k_t5  = 8.35 * omega, k_i5  = 1.94 * omega,

    # Maximum transcription rates (omega-scaled)
    V_1max = 1    * omega,
    V_2max = 2.92 * omega,
    V_3max = 1.9  * omega,
    V_4max = 10.9 * omega,
    V_5max = V5max * omega
  )
}


#' Reaction propensities for stochastic simulation
#'
#' Computes the 44 reaction propensities for a given state, in the format
#' expected by \pkg{adaptivetau}. With consistent `omega` scaling between state
#' and parameters, every propensity scales linearly with `omega`.
#'
#' @param x State vector (19 species; see [relogio_species_names()]).
#' @param params Parameter list from [relogio_params()].
#' @param t Current time (unused; required by the \pkg{adaptivetau} interface).
#'
#' @return A numeric vector of 44 reaction propensities.
#' @export
#' @examples
#' x <- relogio_initial_state(omega = 1, discretize = FALSE)
#' length(relogio_rates_stochastic(x, relogio_params(omega = 1), 0))  # 44
relogio_rates_stochastic <- function(x, params, t) {
  p <- params  # shorthand
  c(
    p$kf_x1 * x[4],                       #  1: CLOCK/BMAL formation
    p$kd_x1 * x[1],                       #  2: CLOCK/BMAL dissociation
    p$d_x1  * x[1],                       #  3: CLOCK/BMAL degradation
    p$ki_z4 * x[15],                      #  4: PER*/CRY nuclear import
    p$ke_x2 * x[2],                       #  5: PER*/CRY nuclear export
    p$d_x2  * x[2],                       #  6: PER*/CRY nuclear degradation
    p$ki_z5 * x[16],                      #  7: PER/CRY nuclear import
    p$ke_x3 * x[3],                       #  8: PER/CRY nuclear export
    p$d_x3  * x[3],                       #  9: PER/CRY nuclear degradation
    p$ki_z8 * x[19],                      # 10: BMAL nuclear import
    p$d_x7  * x[4],                       # 11: BMAL nuclear degradation
    p$ki_z6 * x[17],                      # 12: REV-ERB nuclear import
    p$d_x5  * x[5],                       # 13: REV-ERB nuclear degradation
    p$ki_z7 * x[18],                      # 14: ROR nuclear import
    p$d_x6  * x[6],                       # 15: ROR nuclear degradation
    .hill_per(x, p),                      # 16: Per transcription
    p$d_y1  * x[7],                       # 17: Per mRNA degradation
    .hill_cry(x, p),                      # 18: Cry transcription
    p$d_y2  * x[8],                       # 19: Cry mRNA degradation
    .hill_reverb(x, p),                   # 20: Rev-erb transcription
    p$d_y3  * x[9],                       # 21: Rev-erb mRNA degradation
    .hill_ror(x, p),                      # 22: Ror transcription
    p$d_y4  * x[10],                      # 23: Ror mRNA degradation
    .hill_bmal(x, p),                     # 24: Bmal transcription
    p$d_y5  * x[11],                      # 25: Bmal mRNA degradation
    p$k_p2  * (x[8] + p$y_20),            # 26: CRY translation
    p$kd_z4 * x[15],                      # 27: PER*/CRY cyto dissociation
    p$kd_z5 * x[16],                      # 28: PER/CRY cyto dissociation
    p$kf_z5 * x[12] * x[13],              # 29: PER/CRY cyto formation
    p$kf_z4 * x[12] * x[14],              # 30: PER*/CRY cyto formation
    p$d_z1  * x[12],                      # 31: CRY cyto degradation
    p$k_p1  * (x[7] + p$y_10),            # 32: PER translation
    p$kd_phz3 * x[14],                    # 33: PER* dephosphorylation
    p$kph_z2  * x[13],                    # 34: PER phosphorylation
    p$d_z2  * x[13],                      # 35: PER cyto degradation
    p$d_z3  * x[14],                      # 36: PER* cyto degradation
    p$d_z4  * x[15],                      # 37: PER*/CRY cyto degradation
    p$d_z5  * x[16],                      # 38: PER/CRY cyto degradation
    p$k_p3  * (x[9] + p$y_30),            # 39: REV-ERB translation
    p$d_z6  * x[17],                      # 40: REV-ERB cyto degradation
    p$k_p4  * (x[10] + p$y_40),           # 41: ROR translation
    p$d_z7  * x[18],                      # 42: ROR cyto degradation
    p$k_p5  * (x[11] + p$y_50),           # 43: BMAL translation
    p$d_z8  * x[19]                       # 44: BMAL cyto degradation
  )
}


#' Derivative function for deterministic ODE integration
#'
#' Returns the time derivative `S %*% rates` in the list format expected by
#' [deSolve::ode()]. The stoichiometry matrix is supplied via `S` so it is built
#' once per integration rather than at every solver step; the default rebuilds
#' it for standalone use.
#'
#' @param t Current time.
#' @param x State vector (19 species).
#' @param params Parameter list (from [relogio_params()]).
#' @param S Stoichiometry matrix (default [relogio_stoichiometry()]).
#'
#' @return A list whose first element is the length-19 derivative vector.
#' @export
#' @examples
#' x <- relogio_initial_state(omega = 1, discretize = FALSE)
#' str(relogio_rates_ode(0, x, relogio_params(omega = 1)))
relogio_rates_ode <- function(t, x, params, S = relogio_stoichiometry()) {
  p <- if (is.list(params)) params else as.list(params)
  list(as.numeric(S %*% relogio_rates_stochastic(x, p, t)))
}


# --- Hill function helpers (internal) ----------------------------------------

#' @noRd
.hill_per <- function(x, p) {
  act <- (x[1] / p$k_t1)^p$b
  inh <- ((x[2] + x[3]) / p$k_i1)^p$c
  p$V_1max * (1 + p$aa * act) / (1 + inh * act + act)
}

#' @noRd
.hill_cry <- function(x, p) {
  act <- (x[1] / p$k_t2)^p$e
  inh <- ((x[2] + x[3]) / p$k_i2)^p$f
  rev_inh <- 1 / (1 + (x[5] / p$k_i21)^p$f1)
  p$V_2max * (1 + p$d * act) / (1 + inh * act + act) * rev_inh
}

#' @noRd
.hill_reverb <- function(x, p) {
  act <- (x[1] / p$k_t3)^p$v
  inh <- ((x[2] + x[3]) / p$k_i3)^p$w
  p$V_3max * (1 + p$g * act) / (1 + inh * act + act)
}

#' @noRd
.hill_ror <- function(x, p) {
  act <- (x[1] / p$k_t4)^p$p
  inh <- ((x[2] + x[3]) / p$k_i4)^p$q
  p$V_4max * (1 + p$h * act) / (1 + inh * act + act)
}

# NOTE: the Bmal denominator (1 + inh + act) is intentionally different from the
# other genes (1 + inh*act + act): ROR activation and REV-ERB repression act
# competitively on the Bmal promoter in the Relogio model.
#' @noRd
.hill_bmal <- function(x, p) {
  act <- (x[6] / p$k_t5)^p$n
  inh <- (x[5] / p$k_i5)^p$m
  p$V_5max * (1 + p$i * act) / (1 + inh + act)
}
