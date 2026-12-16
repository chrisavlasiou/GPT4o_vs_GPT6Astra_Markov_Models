# Step 1: User-supplied inputs only. Sourcing this file produces no output.
# Costs retain the supplied units; no currency or price year was specified.
# Duration-dependent progression utility will be implemented in a later step.

tmz_inputs <- list(
  transitions = data.frame(
    treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
    stable_to_progressive = c(0.0956, 0.0894),
    stable_to_death = c(0.0464, 0.0397),
    progressive_to_death = c(0.0861, 0.0689),
    stringsAsFactors = FALSE
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = data.frame(
    treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
    stable_months_1_to_3 = c(1944, 1944),
    stable_months_4_to_6 = c(2453, 2453),
    stable_subsequent_months = c(350, 2453),
    progressive = c(2720, 2720),
    death = c(0, 0),
    stringsAsFactors = FALSE
  ),
  design = list(
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Step 1: User-supplied inputs only. Sourcing this file produces no output.
# Costs retain the supplied units; no currency or price year was specified.
# Duration-dependent progression utility will be implemented in a later step.

tmz_inputs <- list(
  transitions = data.frame(
    treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
    stable_to_progressive = c(0.0956, 0.0894),
    stable_to_death = c(0.0464, 0.0397),
    progressive_to_death = c(0.0861, 0.0689),
    stringsAsFactors = FALSE
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = data.frame(
    treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
    stable_months_1_to_3 = c(1944, 1944),
    stable_months_4_to_6 = c(2453, 2453),
    stable_subsequent_months = c(350, 2453),
    progressive = c(2720, 2720),
    death = c(0, 0),
    stringsAsFactors = FALSE
  ),
  design = list(
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Step 2: Markov traces.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing. Probabilities are applied once per monthly transition.
# Requested indexing: 60 rows, with cycle 1 at baseline (elapsed month 0).
# Consequently, cycle 60 is after 59 transitions (elapsed month 59).
# This trace does not include an additional end-of-month-60 distribution.
states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L

make_transition_matrix <- function(stable_to_progressive,
                                   stable_to_death,
                                   progressive_to_death) {
  # Rows are origin states; columns are destination states.
  p <- matrix(c(
    1 - stable_to_progressive - stable_to_death,
    stable_to_progressive, stable_to_death,
    0, 1 - progressive_to_death, progressive_to_death,
    0, 0, 1
  ), nrow = 3L, byrow = TRUE, dimnames = list(states, states))
  stopifnot(all(is.finite(p)), all(p >= 0), all(p <= 1),
            all(abs(rowSums(p) - 1) < 1e-12))
  p
}

calculate_trace <- function(p, initial, n_cycles) {
  stopifnot(n_cycles >= 1L, n_cycles == as.integer(n_cycles),
            identical(names(initial), colnames(p)),
            all(is.finite(initial)), all(initial >= 0),
            abs(sum(initial) - 1) < 1e-12)
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(initial),
                      dimnames = list(NULL, names(initial)))
  occupancy[1L, ] <- initial  # No transition applied to cycle 1.
  if (n_cycles > 1L) {
    for (cycle in seq.int(2L, n_cycles)) {
      occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% p
    }
  }
  stopifnot(all(abs(rowSums(occupancy) - 1) < 1e-10),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12))
  data.frame(cycle = seq_len(n_cycles), occupancy, row.names = NULL)
}

transition_matrices <- setNames(
  lapply(seq_len(nrow(tmz_inputs$transitions)), function(i) {
    x <- tmz_inputs$transitions[i, ]
    make_transition_matrix(x$stable_to_progressive, x$stable_to_death,
                           x$progressive_to_death)
  }), tmz_inputs$transitions$treatment
)
markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial = initial_distribution, n_cycles = n_cycles)
trace_standard_tmz <- markov_traces[["Standard TMZ therapy"]]
trace_long_term_tmz <- markov_traces[["Long-term TMZ therapy"]]

# Verify exact indexing, unchanged baseline, and the first transition.
for (treatment in names(markov_traces)) {
  trace <- markov_traces[[treatment]]
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60),
            all(as.numeric(trace[1L, states]) == initial_distribution),
            all(abs(as.numeric(trace[2L, states]) -
                      as.numeric(initial_distribution %*%
                                   transition_matrices[[treatment]])) < 1e-12),
            all(diff(trace$death) >= -1e-12))
}
# Results remain in the objects above; no automatic printing or file export.

# Step 3: Run after tmz_markov_trace.R in the same R session.
# Uses existing inputs and traces; does not redefine the input data.
# Implements the requested calendar-cycle schedule for everyone in progression.
# This is not a patient-specific time-since-progression calculation: later
# entrants receive the progressive utility corresponding to the model cycle.
# The decrement is interpreted as 0.02 utility units per monthly decrement.
# Utility * occupancy * one month gives QALMs; divide QALMs by 12 for QALYs.
# Death has zero utility.

if (!exists("tmz_inputs") || !exists("trace_standard_tmz") ||
    !exists("trace_long_term_tmz")) {
  stop("Run tmz_markov_trace.R in this R session before running tmz_qalms.R.")
}

calculate_qalms <- function(trace, inputs) {
  stopifnot(nrow(trace) == 60L, identical(as.integer(trace$cycle), 1:60),
            inputs$design$cycle_length_months == 1,
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  
  # Cycles 1-2: no decrement; cycles 3-25: 1-23 decrements;
  # cycles 26-60: retain all 23 decrements.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    inputs$utilities$decrement_per_consecutive_month_of_progression *
    decrement_count
  
  result <- trace
  result$progressive_decrement_count <- decrement_count
  result$stable_utility <- inputs$utilities$stable
  result$progressive_utility <- progressive_utility
  result$death_utility <- 0
  result$stable_qalms <- result$stable * result$stable_utility *
    inputs$design$cycle_length_months
  result$progressive_qalms <- result$progressive *
    result$progressive_utility * inputs$design$cycle_length_months
  result$death_qalms <- result$death * result$death_utility *
    inputs$design$cycle_length_months
  result$cycle_qalms <- result$stable_qalms + result$progressive_qalms +
    result$death_qalms
  result$cumulative_qalms <- cumsum(result$cycle_qalms)
  
  # Boundary checks: exactly 23 decreases, then a constant plateau.
  stopifnot(all(decrement_count[1:2] == 0L),
            identical(as.integer(decrement_count[3:25]), 1:23),
            all(decrement_count[26:60] == 23L),
            all(progressive_utility[26:60] == progressive_utility[25]),
            sum(diff(progressive_utility) < -1e-12) == 23L)
  result
}

qalms_standard_tmz <- calculate_qalms(trace_standard_tmz, tmz_inputs)
qalms_long_term_tmz <- calculate_qalms(trace_long_term_tmz, tmz_inputs)
qalms_by_cycle <- rbind(
  data.frame(treatment = "Standard TMZ therapy", qalms_standard_tmz),
  data.frame(treatment = "Long-term TMZ therapy", qalms_long_term_tmz)
)
rownames(qalms_by_cycle) <- NULL
qalms_totals <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)
# Undiscounted totals; no half-cycle correction. All 60 requested rows count.
print(qalms_by_cycle, row.names = FALSE, max = nrow(qalms_by_cycle) *
        ncol(qalms_by_cycle))
print(qalms_totals, row.names = FALSE)

qalms_totals$total_qalys <- qalms_totals$total_qalms / 12
print(qalms_totals[c("treatment", "total_qalys")], row.names = FALSE)

# Step 4: Run after tmz_markov_trace.R in the same R session.
# Reuses the existing inputs and traces without redefining data.
# Cycle 1 is baseline; cycle 2 is month 1, ..., cycle 60 is month 59.
# Per instruction, baseline also incurs a full cycle of costs.
# These are undiscounted expected costs per initial patient, with no
# half-cycle correction. Currency and price year were not specified.

if (!exists("tmz_inputs") || !exists("trace_standard_tmz") ||
    !exists("trace_long_term_tmz")) {
  stop("Run tmz_markov_trace.R in this R session before running tmz_costs.R.")
}

calculate_cycle_costs <- function(trace, treatment, inputs) {
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), 1:60),
            inputs$design$cycle_length_months == 1,
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  unit_costs <- inputs$costs[inputs$costs$treatment == treatment, , drop = FALSE]
  stopifnot(nrow(unit_costs) == 1L)
  
  # Baseline and months 1-3: cycles 1-4 (4 rows).
  # Months 4-6: cycles 5-7 (3 rows).
  # Subsequent months: cycles 8-60 (53 rows).
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, unit_costs$stable_months_1_to_3,
    ifelse(trace$cycle <= 7L, unit_costs$stable_months_4_to_6,
           unit_costs$stable_subsequent_months)
  )
  stopifnot(sum(trace$cycle <= 4L) == 4L,
            sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
            sum(trace$cycle >= 8L) == 53L)
  
  result <- data.frame(treatment = treatment, trace, row.names = NULL)
  result$elapsed_month <- result$cycle - 1L
  result$stable_unit_cost <- stable_unit_cost
  result$progressive_unit_cost <- unit_costs$progressive
  result$death_unit_cost <- unit_costs$death
  result$stable_cost <- result$stable * result$stable_unit_cost
  result$progressive_cost <- result$progressive * result$progressive_unit_cost
  result$death_cost <- result$death * result$death_unit_cost
  result$cycle_cost <- result$stable_cost + result$progressive_cost +
    result$death_cost
  result$cumulative_cost <- cumsum(result$cycle_cost)
  result
}

costs_standard_tmz <- calculate_cycle_costs(
  trace_standard_tmz, "Standard TMZ therapy", tmz_inputs
)
costs_long_term_tmz <- calculate_cycle_costs(
  trace_long_term_tmz, "Long-term TMZ therapy", tmz_inputs
)
costs_by_cycle <- rbind(costs_standard_tmz, costs_long_term_tmz)
rownames(costs_by_cycle) <- NULL
cost_totals <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)
# Retain full precision for all calculations; display every cycle.
print(costs_by_cycle, row.names = FALSE,
      max = nrow(costs_by_cycle) * ncol(costs_by_cycle))
print(cost_totals, row.names = FALSE)

# Step 5: Run after tmz_qalms.R and tmz_costs.R in the same R session.
# Long-term TMZ therapy compared with Standard TMZ therapy.
# Reuses full-precision totals; rounds only the displayed ICERs.
if (!exists("qalms_totals") || !exists("cost_totals")) {
  stop("Run tmz_qalms.R and tmz_costs.R before running tmz_icer.R.")
}

icer_treatments <- c("Standard TMZ therapy", "Long-term TMZ therapy")
stopifnot(all(vapply(icer_treatments, function(x) {
  sum(cost_totals$treatment == x) == 1L &&
    sum(qalms_totals$treatment == x) == 1L
}, logical(1))))
icer_costs <- cost_totals$total_cost[
  match(icer_treatments, cost_totals$treatment)
]
icer_qalms <- qalms_totals$total_qalms[
  match(icer_treatments, qalms_totals$treatment)
]
stopifnot(all(is.finite(icer_costs)), all(is.finite(icer_qalms)))

incremental_cost <- icer_costs[2L] - icer_costs[1L]
incremental_qalms <- icer_qalms[2L] - icer_qalms[1L]
incremental_qalys <- incremental_qalms / 12
if (incremental_qalms == 0) {
  stop("ICER is undefined because incremental effectiveness is zero.")
}
icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Numeric results retain full precision for subsequent calculations.
icer_results <- data.frame(
  comparison = "Long-term TMZ versus Standard TMZ",
  incremental_cost = incremental_cost,
  incremental_qalms = incremental_qalms,
  incremental_qalys = incremental_qalys,
  icer_per_qalm = icer_per_qalm,
  icer_per_qaly = icer_per_qaly
)
# Fixed-point display: nearest whole cost unit, with no decimal places.
cat("Long-term TMZ versus Standard TMZ\n")
cat(sprintf("ICER per QALM: %.0f\n", icer_per_qalm))
cat(sprintf("ICER per QALY: %.0f\n", icer_per_qaly))