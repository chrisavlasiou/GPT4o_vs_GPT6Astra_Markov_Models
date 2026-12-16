# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Transition probabilities are per monthly cycle; currency is unspecified.

tmz_inputs <- list(
  states = c("stable", "progressive", "death"),
  transition_probabilities = list(
    standard_tmz = c(
      stable_to_progressive = 0.0956,
      stable_to_death = 0.0464,
      progressive_to_death = 0.0861
    ),
    long_term_tmz = c(
      stable_to_progressive = 0.0894,
      stable_to_death = 0.0397,
      progressive_to_death = 0.0689
    )
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(
      stable_months_1_to_3 = 1944,
      stable_months_4_to_6 = 2453,
      stable_subsequent_months = 350,
      progressive = 2720,
      death = 0
    ),
    long_term_tmz = c(
      stable_months_1_to_3 = 1944,
      stable_months_4_to_6 = 2453,
      stable_subsequent_months = 2453,
      progressive = 2720,
      death = 0
    )
  ),
  design = list(
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Transition probabilities are per monthly cycle; currency is unspecified.

tmz_inputs <- list(
  states = c("stable", "progressive", "death"),
  transition_probabilities = list(
    standard_tmz = c(
      stable_to_progressive = 0.0956,
      stable_to_death = 0.0464,
      progressive_to_death = 0.0861
    ),
    long_term_tmz = c(
      stable_to_progressive = 0.0894,
      stable_to_death = 0.0397,
      progressive_to_death = 0.0689
    )
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(
      stable_months_1_to_3 = 1944,
      stable_months_4_to_6 = 2453,
      stable_subsequent_months = 350,
      progressive = 2720,
      death = 0
    ),
    long_term_tmz = c(
      stable_months_1_to_3 = 1944,
      stable_months_4_to_6 = 2453,
      stable_subsequent_months = 2453,
      progressive = 2720,
      death = 0
    )
  ),
  design = list(
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Step 2: Calculate state occupancy for exactly 60 recorded cycles.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing. Rows of each transition matrix are origin states,
# columns are destination states. Entries are monthly probabilities.
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L

make_transition_matrix <- function(probabilities) {
  states <- c("stable", "progressive", "death")
  p_sp <- unname(probabilities["stable_to_progressive"])
  p_sd <- unname(probabilities["stable_to_death"])
  p_pd <- unname(probabilities["progressive_to_death"])
  transition_matrix <- matrix(
    c(1 - p_sp - p_sd, p_sp, p_sd,
      0, 1 - p_pd, p_pd,
      0, 0, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(
    all(is.finite(transition_matrix)),
    all(transition_matrix >= 0 & transition_matrix <= 1),
    all(abs(rowSums(transition_matrix) - 1) < 1e-12)
  )
  transition_matrix
}

calculate_markov_trace <- function(transition_matrix, initial_distribution) {
  states <- colnames(transition_matrix)
  stopifnot(setequal(names(initial_distribution), states))
  initial_distribution <- initial_distribution[states]
  stopifnot(
    all(is.finite(initial_distribution)),
    all(initial_distribution >= 0),
    abs(sum(initial_distribution) - 1) < 1e-12
  )
  occupancy <- matrix(
    NA_real_, nrow = n_cycles, ncol = length(states),
    dimnames = list(NULL, states)
  )
  # Cycle 1 is the initial distribution: no transition is applied here.
  occupancy[1L, ] <- initial_distribution
  # Exactly 59 transitions generate cycles 2 through 60.
  for (cycle in seq.int(2L, n_cycles)) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% transition_matrix
  }
  trace <- data.frame(cycle = seq_len(n_cycles), occupancy,
                      row.names = NULL, check.names = FALSE)
  stopifnot(
    nrow(trace) == 60L,
    identical(trace$cycle, seq_len(60L)),
    all(occupancy[1L, ] == initial_distribution),
    all(abs(rowSums(occupancy) - 1) < 1e-12),
    all(occupancy >= -1e-12 & occupancy <= 1 + 1e-12)
  )
  trace
}

transition_matrices <- lapply(
  tmz_inputs$transition_probabilities, make_transition_matrix
)
markov_traces <- lapply(
  transition_matrices, calculate_markov_trace,
  initial_distribution = initial_distribution
)
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Results remain stored without automatic printing or file export.
# To inspect a trace, run trace_standard_tmz or trace_long_term_tmz.

# Step 3: Calculate QALMs from the existing inputs and Markov traces.
# Run tmz_markov_trace.R first in the same R session.
# No input data or transition calculations are redefined here.
# The requested decrement is applied to utility by MODEL CYCLE:
# cycles 1-2: no decrement; cycles 3-25: 1-23 decrements;
# cycles 26-60: retain the 23-decrement utility from cycle 25.
# Thus all progressive patients in a given cycle receive the same utility,
# irrespective of when they entered progression. This is not a calculation
# based on each patient's individual duration in progression.
# Death contributes zero QALMs. No discounting or half-cycle correction.

required_objects <- c("tmz_inputs", "trace_standard_tmz", "trace_long_term_tmz")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]
if (length(missing_objects) > 0L) {
  stop("Run tmz_markov_trace.R first. Missing objects: ",
       paste(missing_objects, collapse = ", "))
}

calculate_cycle_qalms <- function(trace, inputs) {
  states <- c("stable", "progressive", "death")
  stopifnot(
    all(c("cycle", states) %in% names(trace)),
    nrow(trace) == 60L,
    identical(as.integer(trace$cycle), seq_len(60L)),
    inputs$design$cycle_length_months == 1
  )
  occupancy <- as.matrix(trace[, states, drop = FALSE])
  stopifnot(
    all(is.finite(occupancy)),
    all(occupancy >= -1e-12 & occupancy <= 1 + 1e-12),
    all(abs(rowSums(occupancy) - 1) < 1e-12)
  )
  
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    inputs$utilities$decrement_per_consecutive_month_of_progression *
    decrement_count
  
  # Utility times state occupancy times months gives QALMs per initial patient.
  # The requested 0.02 decrement is interpreted as utility points per month.
  stable_qalms <- trace$stable * inputs$utilities$stable *
    inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    inputs$design$cycle_length_months
  death_qalms <- trace$death * 0
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  stopifnot(
    all(decrement_count[1:2] == 0L),
    all(decrement_count[3:25] == seq_len(23L)),
    all(decrement_count[26:60] == 23L),
    all(progressive_utility[26:60] == progressive_utility[25])
  )
  
  data.frame(
    cycle = trace$cycle,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_utility = inputs$utilities$stable,
    progressive_utility = progressive_utility,
    death_utility = 0,
    decrement_count = decrement_count,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = cycle_qalms,
    cumulative_qalms = cumsum(cycle_qalms)
  )
}

qalms_standard_tmz <- calculate_cycle_qalms(trace_standard_tmz, tmz_inputs)
qalms_long_term_tmz <- calculate_cycle_qalms(trace_long_term_tmz, tmz_inputs)

qalm_totals <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Print all 60 cycles for each treatment, followed by totals.
cat("\nStandard TMZ therapy: QALMs per cycle\n")
print(qalms_standard_tmz, row.names = FALSE, max = 10000)
cat("\nLong-term TMZ therapy: QALMs per cycle\n")
print(qalms_long_term_tmz, row.names = FALSE, max = 10000)
cat("\nTotal QALMs per initial patient\n")
print(qalm_totals, row.names = FALSE)

qalm_totals$total_qalys <- qalm_totals$total_qalms / 12
print(qalm_totals[, c("treatment", "total_qalys")], row.names = FALSE)

# Step 4: State-weighted costs for exactly 60 recorded cycles.
# Run tmz_markov_trace.R first in the same R session.
# Uses existing inputs and traces; no input data are redefined.
# Cycle 1 is the initial distribution (month 0) and incurs costs.
# Cycle 2 is month 1, ..., cycle 60 is month 59.
# Stable cost bands: cycles 1-4, cycles 5-7, and cycles 8-60.
# Costs are per initial patient, in the supplied (unspecified) currency.
# No discounting or half-cycle correction is applied.

required_objects <- c("tmz_inputs", "trace_standard_tmz", "trace_long_term_tmz")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]
if (length(missing_objects) > 0L) {
  stop("Run tmz_markov_trace.R first. Missing objects: ",
       paste(missing_objects, collapse = ", "))
}

calculate_cycle_costs <- function(trace, unit_costs) {
  states <- c("stable", "progressive", "death")
  required_costs <- c("stable_months_1_to_3", "stable_months_4_to_6",
                      "stable_subsequent_months", "progressive", "death")
  stopifnot(
    all(c("cycle", states) %in% names(trace)),
    nrow(trace) == 60L,
    all(trace$cycle == seq_len(60L)),
    all(required_costs %in% names(unit_costs)),
    all(is.finite(unit_costs[required_costs])),
    all(unit_costs[required_costs] >= 0)
  )
  occupancy <- as.matrix(trace[, states, drop = FALSE])
  stopifnot(
    all(is.finite(occupancy)),
    all(occupancy >= -1e-12 & occupancy <= 1 + 1e-12),
    all(abs(rowSums(occupancy) - 1) < 1e-12)
  )
  
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, unname(unit_costs["stable_months_1_to_3"]),
    ifelse(trace$cycle <= 7L, unname(unit_costs["stable_months_4_to_6"]),
           unname(unit_costs["stable_subsequent_months"]))
  )
  progressive_unit_cost <- unname(unit_costs["progressive"])
  death_unit_cost <- unname(unit_costs["death"])
  
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * progressive_unit_cost
  death_cost <- trace$death * death_unit_cost
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  stopifnot(
    sum(trace$cycle <= 4L) == 4L,
    sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
    sum(trace$cycle >= 8L) == 53L
  )
  
  data.frame(
    cycle = trace$cycle,
    month = trace$cycle - 1L,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = progressive_unit_cost,
    death_unit_cost = death_unit_cost,
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost)
  )
}

costs_standard_tmz <- calculate_cycle_costs(
  trace_standard_tmz, tmz_inputs$costs$standard_tmz
)
costs_long_term_tmz <- calculate_cycle_costs(
  trace_long_term_tmz, tmz_inputs$costs$long_term_tmz
)

# Sum unrounded costs across all 60 cycles, including cycle 1.
cost_totals <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

cat("\nStandard TMZ therapy: costs per cycle\n")
print(costs_standard_tmz, row.names = FALSE, max = 10000)
cat("\nLong-term TMZ therapy: costs per cycle\n")
print(costs_long_term_tmz, row.names = FALSE, max = 10000)
cat("\nTotal costs per initial patient\n")
print(cost_totals, row.names = FALSE, digits = 10)

# Step 5: ICERs for Long-term TMZ therapy versus Standard TMZ therapy.
# Run tmz_markov_trace.R, tmz_qalms.R and tmz_costs.R first.
# Reuses existing totals without redefining data or rounding inputs.
# ICER = incremental cost / incremental health benefit.

required_objects <- c("cost_totals", "qalm_totals")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]
if (length(missing_objects) > 0L) {
  stop("Run the QALM and cost scripts first. Missing objects: ",
       paste(missing_objects, collapse = ", "))
}

comparators <- c("Standard TMZ therapy", "Long-term TMZ therapy")
stopifnot(
  all(c("treatment", "total_cost") %in% names(cost_totals)),
  all(c("treatment", "total_qalms") %in% names(qalm_totals)),
  all(vapply(comparators, function(x) sum(cost_totals$treatment == x) == 1L,
             logical(1))),
  all(vapply(comparators, function(x) sum(qalm_totals$treatment == x) == 1L,
             logical(1)))
)

# Match by treatment name so input row order cannot alter the comparison.
costs <- cost_totals$total_cost[match(comparators, cost_totals$treatment)]
qalms <- qalm_totals$total_qalms[match(comparators, qalm_totals$treatment)]
stopifnot(all(is.finite(costs)), all(is.finite(qalms)))

incremental_cost <- costs[2L] - costs[1L]
incremental_qalms <- qalms[2L] - qalms[1L]
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICER is undefined because incremental health benefit is zero.")
}

icer_results <- data.frame(
  comparison = "Long-term TMZ therapy versus Standard TMZ therapy",
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_effect = c(incremental_qalms, incremental_qalys),
  icer = incremental_cost / c(incremental_qalms, incremental_qalys)
)

# Retain full precision in icer_results; format only the displayed ICERs.
icer_display <- data.frame(
  measure = c("ICER per QALM gained", "ICER per QALY gained"),
  ICER = formatC(icer_results$icer, format = "f", digits = 0, big.mark = ",")
)
cat("\nLong-term TMZ therapy versus Standard TMZ therapy\n")
print(icer_display, row.names = FALSE, right = FALSE)
