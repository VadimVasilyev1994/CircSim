# =============================================================================
# Internal utilities and constants
# =============================================================================

#' Null-coalescing operator
#'
#' Returns `lhs` unless it is `NULL`, in which case `rhs` is returned. Vendored
#' internally so the package does not require R >= 4.4 (where `%||%` is in base)
#' nor an `rlang` dependency.
#'
#' @param lhs,rhs Values to test / fall back to.
#' @return `lhs` if not `NULL`, otherwise `rhs`.
#' @noRd
`%||%` <- function(lhs, rhs) if (is.null(lhs)) rhs else lhs


#' Intrinsic free-running period of the Relogio model (hours)
#'
#' Approximate deterministic free-running period of the default parameter set,
#' used to set stochastic simulation length from a requested number of cycles.
#' Verified numerically (peak-to-peak of nuclear PER) at the default parameters.
#'
#' @noRd
RELOGIO_PERIOD <- 25.276


#' Species names for the 19-variable Relogio state vector
#'
#' Returns the ordered names of the 19 state variables, matching the row order
#' of [relogio_stoichiometry()] and the element order of
#' [relogio_initial_state()]. Used to label simulation output columns.
#'
#' @return A length-19 character vector of species names.
#' @export
#' @examples
#' relogio_species_names()
relogio_species_names <- function() {
  c(
    "CLOCK_BMAL1",   # 1  nuclear CLOCK/BMAL1 complex
    "PERp_CRY_nuc",  # 2  PER*/CRY, nuclear (phosphorylated)
    "PER_CRY_nuc",   # 3  PER/CRY, nuclear
    "BMAL_nuc",      # 4  BMAL, nuclear
    "REVERB_nuc",    # 5  REV-ERB, nuclear
    "ROR_nuc",       # 6  ROR, nuclear
    "Per_mRNA",      # 7
    "Cry_mRNA",      # 8
    "Reverb_mRNA",   # 9
    "Ror_mRNA",      # 10
    "Bmal_mRNA",     # 11
    "CRY_cyt",       # 12
    "PER_cyt",       # 13
    "PERp_cyt",      # 14 PER*, cytoplasmic (phosphorylated)
    "PERp_CRY_cyt",  # 15 PER*/CRY, cytoplasmic
    "PER_CRY_cyt",   # 16 PER/CRY, cytoplasmic
    "REVERB_cyt",    # 17
    "ROR_cyt",       # 18
    "BMAL_cyt"       # 19
  )
}

# Declare bare column names used in NSE (dplyr / ggplot2) to keep R CMD check
# free of "no visible binding for global variable" notes.
utils::globalVariables(c(
  "time", "expression", "gene", "clock_status", "individual", "d_y1",
  "time_1st_peak", "Per", "Cry", "Rev-erb", "Ror", "Bmal"
))
