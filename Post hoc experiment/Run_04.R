# Step 1: User-supplied inputs only. Sourcing this file prints nothing.
# Transition probabilities are stored for the specified monthly cycle.
inputs <- list(
  transitions = list(
    standard_tmz = c(stable_to_progressive = 0.0956,
                     stable_to_death = 0.0464,
                     progressive_to_death = 0.0861),
    long_term_tmz = c(stable_to_progressive = 0.0894,
                      stable_to_death = 0.0397,
                      progressive_to_death = 0.0689)
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(stable_months_1_to_3 = 1944,
                     stable_months_4_to_6 = 2453,
                     stable_subsequent_months = 350,
                     progressive = 2720,
                     death = 0),
    long_term_tmz = c(stable_months_1_to_3 = 1944,
                      stable_months_4_to_6 = 2453,
                      stable_subsequent_months = 2453,
                      progressive = 2720,
                      death = 0)
  ),
  design = list(cycle_length_months = 1L, time_horizon_months = 60L)
)

# Three-state cohort Markov traces for Standard and Long-term TMZ.
# Self-contained script: input definitions are included below.
# Step 1: User-supplied inputs only. Sourcing this file prints nothing.
# Transition probabilities are stored for the specified monthly cycle.
inputs <- list(
  transitions = list(
    standard_tmz = c(stable_to_progressive = 0.0956,
                     stable_to_death = 0.0464,
                     progressive_to_death = 0.0861),
    long_term_tmz = c(stable_to_progressive = 0.0894,
                      stable_to_death = 0.0397,
                      progressive_to_death = 0.0689)
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(stable_months_1_to_3 = 1944,
                     stable_months_4_to_6 = 2453,
                     stable_subsequent_months = 350,
                     progressive = 2720,
                     death = 0),
    long_term_tmz = c(stable_months_1_to_3 = 1944,
                      stable_months_4_to_6 = 2453,
                      stable_subsequent_months = 2453,
                      progressive = 2720,
                      death = 0)
  ),
  design = list(cycle_length_months = 1L, time_horizon_months = 60L)
)

# Assumptions: all patients initially stable; no recovery from progression;
# death is absorbing. Traces represent cohort proportions.
states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L

make_transition_matrix <- function(probabilities) {
  sp <- unname(probabilities["stable_to_progressive"])
  sd <- unname(probabilities["stable_to_death"])
  pd <- unname(probabilities["progressive_to_death"])
  # Rows are origin states; columns are destination states.
  transition_matrix <- matrix(
    c(1 - sp - sd, sp, sd,
      0, 1 - pd, pd,
      0, 0, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0), all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix, initial, n_cycles) {
  stopifnot(n_cycles == 60L,
            identical(names(initial), colnames(transition_matrix)),
            all(is.finite(initial)), all(initial >= 0),
            abs(sum(initial) - 1) < 1e-12)
  trace <- matrix(0, nrow = n_cycles, ncol = length(states),
                  dimnames = list(NULL, states))
  # Cycle 1 is the initial distribution: no transition is applied.
  trace[1L, ] <- initial
  # Exactly 59 transitions, ending at cycle 60.
  for (cycle in seq.int(2L, n_cycles)) {
    trace[cycle, ] <- trace[cycle - 1L, ] %*% transition_matrix
  }
  result <- data.frame(cycle = seq_len(n_cycles), trace,
                       row.names = NULL, check.names = FALSE)
  stopifnot(nrow(result) == 60L,
            identical(result$cycle, 1:60),
            all(trace[1L, ] == initial),
            all(abs(rowSums(trace) - 1) < 1e-12),
            all(trace >= -1e-12), all(trace <= 1 + 1e-12),
            all(diff(trace[, "death"]) >= -1e-12))
  result
}

transition_matrices <- lapply(inputs$transitions, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial = initial_distribution, n_cycles = n_cycles)

trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Results remain available as the two data frames above; no automatic printing.
# Utilities and costs do not affect state occupancy and are not applied here.

# Step 3: Cycle-specific and total QALMs, using existing inputs and traces.
# Run tmz_markov_traces.R first in the same R session.
# This script does not redefine or reload input data or Markov traces.
# The requested decrement is applied to utility (0.02 utility units/month).
# It is not divided by 12: utility * months gives QALMs.
# This is a calendar-cycle schedule, not an individual time-in-progression
# schedule. All progressive patients in a cycle receive the same utility.
# Death has zero utility. No discounting or half-cycle correction is applied.

required_objects <- c("inputs", "trace_standard_tmz", "trace_long_term_tmz")
if (!all(vapply(required_objects, exists, logical(1), inherits = TRUE))) {
  stop("Run tmz_markov_traces.R first in the same R session.")
}

calculate_qalms <- function(trace, utilities, cycle_length_months) {
  stopifnot(identical(trace$cycle, seq_len(60L)),
            all(c("stable", "progressive", "death") %in% names(trace)),
            cycle_length_months == 1)
  occupancy <- as.matrix(trace[, c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-12))
  
  # Cycles 1-2: no decrement. Cycles 3-25: decrements 1-23.
  # Cycles 26-60: retain decrement 23, without resetting utility.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- utilities$progressive -
    decrement_count * utilities$decrement_per_consecutive_month_of_progression
  
  stable_qalms <- trace$stable * utilities$stable * cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility * cycle_length_months
  death_qalms <- trace$death * 0
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  result <- data.frame(
    cycle = trace$cycle,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_utility = utilities$stable,
    progressive_utility = progressive_utility,
    death_utility = 0,
    decrement_count = decrement_count,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = cycle_qalms,
    cumulative_qalms = cumsum(cycle_qalms)
  )
  # Check the start, end and plateau of the requested decrement schedule.
  stopifnot(all(decrement_count[1:2] == 0),
            identical(decrement_count[3:25], seq_len(23L)),
            all(decrement_count[26:60] == 23),
            all(progressive_utility[26:60] == progressive_utility[25]),
            nrow(result) == 60L)
  result
}

qalms_standard_tmz <- calculate_qalms(
  trace_standard_tmz, inputs$utilities, inputs$design$cycle_length_months
)
qalms_long_term_tmz <- calculate_qalms(
  trace_long_term_tmz, inputs$utilities, inputs$design$cycle_length_months
)

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Print all 60 cycle results per treatment, followed by totals.
cat("\nStandard TMZ therapy: QALMs per cycle\n")
print(qalms_standard_tmz, row.names = FALSE, max = 10000)
cat("\nLong-term TMZ therapy: QALMs per cycle\n")
print(qalms_long_term_tmz, row.names = FALSE, max = 10000)
cat("\nTotal QALMs per patient over cycles 1-60\n")
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)
print(total_qalys, row.names = FALSE)

# Cycle-specific and total costs using existing inputs and Markov traces.
# Run tmz_markov_traces.R first in the same R session.
# No input data or traces are redefined or reloaded here.
# Costs are per patient, undiscounted, with no half-cycle correction.
# Cycle 1 is the initial distribution and is costed as explicitly requested.

required_objects <- c("inputs", "trace_standard_tmz", "trace_long_term_tmz")
if (!all(vapply(required_objects, exists, logical(1), inherits = TRUE))) {
  stop("Run tmz_markov_traces.R first in the same R session.")
}

calculate_cycle_costs <- function(trace, unit_costs) {
  stopifnot(identical(trace$cycle, seq_len(60L)),
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[, c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-12))
  required_costs <- c("stable_months_1_to_3", "stable_months_4_to_6",
                      "stable_subsequent_months", "progressive", "death")
  stopifnot(all(required_costs %in% names(unit_costs)),
            all(is.finite(unit_costs[required_costs])))
  
  # Calendar month = cycle - 1; cycle 1 is the initial distribution.
  # Stable cost bands: cycles 1-4 (4), 5-7 (3), and 8-60 (53).
  cost_band <- ifelse(trace$cycle <= 4L, "stable_months_1_to_3",
                      ifelse(trace$cycle <= 7L, "stable_months_4_to_6",
                             "stable_subsequent_months"))
  stable_unit_cost <- unname(unit_costs[cost_band])
  progressive_unit_cost <- unname(unit_costs["progressive"])
  death_unit_cost <- unname(unit_costs["death"])
  
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * progressive_unit_cost
  death_cost <- trace$death * death_unit_cost
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  result <- data.frame(
    cycle = trace$cycle,
    month = trace$cycle - 1L,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_cost_band = cost_band,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = progressive_unit_cost,
    death_unit_cost = death_unit_cost,
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost)
  )
  stopifnot(nrow(result) == 60L,
            sum(cost_band == "stable_months_1_to_3") == 4L,
            sum(cost_band == "stable_months_4_to_6") == 3L,
            sum(cost_band == "stable_subsequent_months") == 53L,
            all(is.finite(cycle_cost)),
            abs(tail(result$cumulative_cost, 1L) - sum(cycle_cost)) < 1e-8)
  result
}

costs_standard_tmz <- calculate_cycle_costs(
  trace_standard_tmz, inputs$costs$standard_tmz
)
costs_long_term_tmz <- calculate_cycle_costs(
  trace_long_term_tmz, inputs$costs$long_term_tmz
)

total_costs <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Keep full precision in stored results; print all 60 cycles per treatment.
cat("\nStandard TMZ therapy: costs per cycle\n")
print(costs_standard_tmz, row.names = FALSE, digits = 10, max = 10000)
cat("\nLong-term TMZ therapy: costs per cycle\n")
print(costs_long_term_tmz, row.names = FALSE, digits = 10, max = 10000)
cat("\nTotal costs per patient over cycles 1-60\n")
print(total_costs, row.names = FALSE, digits = 10)

# ICER: Long-term TMZ versus Standard TMZ.
# Run tmz_markov_traces.R, tmz_qalms.R and tmz_costs.R first.
# Reuses full-precision results; no input data are redefined.

if (!exists("total_costs") || !exists("total_qalms")) {
  stop("Run the Markov trace, QALM and cost scripts first.")
}

comparator <- "Standard TMZ therapy"
intervention <- "Long-term TMZ therapy"

get_total <- function(results, treatment_name, value_column) {
  stopifnot(all(c("treatment", value_column) %in% names(results)))
  value <- results[[value_column]][results$treatment == treatment_name]
  stopifnot(length(value) == 1L, is.finite(value))
  unname(value)
}

incremental_cost <-
  get_total(total_costs, intervention, "total_cost") -
  get_total(total_costs, comparator, "total_cost")
incremental_qalms <-
  get_total(total_qalms, intervention, "total_qalms") -
  get_total(total_qalms, comparator, "total_qalms")
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICER is undefined because incremental health benefit is zero.")
}

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Preserve full precision in numeric results; round only for display.
icer_results <- data.frame(
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_benefit = c(incremental_qalms, incremental_qalys),
  icer = c(icer_per_qalm, icer_per_qaly)
)

icer_display <- data.frame(
  measure = c("Cost per additional QALM", "Cost per additional QALY"),
  ICER = sprintf("%.0f", icer_results$icer)
)
cat("\nLong-term TMZ versus Standard TMZ\n")
print(icer_display, row.names = FALSE, right = FALSE)