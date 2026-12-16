# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Transition probabilities are per one-month cycle.
# Currency and price year were not supplied.
inputs <- list(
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

# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Transition probabilities are per one-month cycle.
# Currency and price year were not supplied.
inputs <- list(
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

# Step 2: Calculate state occupancy for exactly 60 numbered cycles.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing. Rows are origin states and columns destination states.
# Cycle 1 is the initial distribution, so there are 59 transitions.
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L
states <- names(initial_distribution)

make_transition_matrix <- function(stable_to_progressive,
                                   stable_to_death,
                                   progressive_to_death) {
  transition_matrix <- matrix(
    c(1 - stable_to_progressive - stable_to_death,
      stable_to_progressive, stable_to_death,
      0, 1 - progressive_to_death, progressive_to_death,
      0, 0, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0), all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix) {
  stopifnot(all(initial_distribution >= 0),
            abs(sum(initial_distribution) - 1) < 1e-12)
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(states),
                      dimnames = list(NULL, states))
  occupancy[1L, ] <- initial_distribution
  for (cycle in seq.int(2L, n_cycles)) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% transition_matrix
  }
  trace <- data.frame(cycle = seq_len(n_cycles), occupancy,
                      row.names = NULL)
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, 1:60),
            all(occupancy[1L, ] == initial_distribution),
            all(abs(rowSums(occupancy) - 1) < 1e-10),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12))
  trace
}

transition_matrices <- setNames(
  lapply(seq_len(nrow(inputs$transitions)), function(i) {
    p <- inputs$transitions[i, ]
    make_transition_matrix(p$stable_to_progressive,
                           p$stable_to_death,
                           p$progressive_to_death)
  }),
  inputs$transitions$treatment
)
markov_traces <- lapply(transition_matrices, calculate_trace)
trace_standard_tmz <- markov_traces[["Standard TMZ therapy"]]
trace_long_term_tmz <- markov_traces[["Long-term TMZ therapy"]]

# Objects remain available when this script is sourced. No automatic printing.
# To inspect a trace, run print(trace_standard_tmz) or print(trace_long_term_tmz).

# Step 3: Run after sourcing tmz_markov_trace.R.
# Reuses existing inputs and traces; no input data are redefined.
# Applies the requested calendar-cycle utility schedule to all patients
# occupying the progressive state, rather than tracking time since entry.
# The supplied 0.02 decrement is interpreted as a utility decrement per
# monthly cycle, consistent with the requested progressive-utility schedule.
# Death contributes zero QALMs. No discounting or half-cycle correction.

if (!exists("inputs") || !exists("markov_traces")) {
  stop("Source tmz_markov_trace.R before running this script.")
}

calculate_qalms <- function(trace) {
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60))
  
  # Zero decrements in cycles 1-2, then 1 through 23 in cycles 3-25.
  # The count remains 23 for cycles 26-60.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    decrement_count *
    inputs$utilities$decrement_per_consecutive_month_of_progression
  
  stable_qalms <- trace$stable * inputs$utilities$stable *
    inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    inputs$design$cycle_length_months
  death_qalms <- rep(0, nrow(trace))
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  result <- data.frame(
    trace,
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
  
  stopifnot(
    all(decrement_count[1:2] == 0L),
    identical(as.integer(decrement_count[3:25]), 1:23),
    all(progressive_utility[26:60] == progressive_utility[25]),
    abs(sum(cycle_qalms) - tail(result$cumulative_qalms, 1)) < 1e-10
  )
  result
}

qalm_results <- lapply(markov_traces, calculate_qalms)
qalm_results_by_cycle <- do.call(rbind, lapply(names(qalm_results), function(treatment) {
  data.frame(treatment = treatment, qalm_results[[treatment]], row.names = NULL)
}))
rownames(qalm_results_by_cycle) <- NULL

total_qalms <- data.frame(
  treatment = names(qalm_results),
  total_qalms = vapply(qalm_results, function(x) sum(x$cycle_qalms), numeric(1)),
  row.names = NULL
)

# Display all 60 cycles for each treatment, followed by treatment totals.
print(qalm_results_by_cycle, row.names = FALSE, max = nrow(qalm_results_by_cycle) *
        ncol(qalm_results_by_cycle))
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)
print(total_qalys, row.names = FALSE)

# Step 4: Run after sourcing tmz_markov_trace.R.
# Reuses existing inputs and traces without redefining input data.
# Cycle 1 is the initial distribution; cycle 2 corresponds to month 1.
# Stable-state cost bands: cycles 1-4, 5-7, and 8-60.
# Costs are undiscounted, with no half-cycle correction.

if (!exists("inputs") || !exists("markov_traces")) {
  stop("Source tmz_markov_trace.R before running this script.")
}

calculate_cycle_costs <- function(trace, treatment) {
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, 1:60))
  unit_costs <- inputs$costs[inputs$costs$treatment == treatment, , drop = FALSE]
  stopifnot(nrow(unit_costs) == 1L)
  
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, unit_costs$stable_months_1_to_3,
    ifelse(trace$cycle <= 7L, unit_costs$stable_months_4_to_6,
           unit_costs$stable_subsequent_months)
  )
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * unit_costs$progressive
  death_cost <- trace$death * unit_costs$death
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  result <- data.frame(
    treatment = treatment,
    trace,
    month = trace$cycle - 1L,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = unit_costs$progressive,
    death_unit_cost = unit_costs$death,
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost),
    row.names = NULL
  )
  stopifnot(
    sum(trace$cycle <= 4L) == 4L,
    sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
    sum(trace$cycle >= 8L) == 53L,
    all(stable_unit_cost[1:4] == unit_costs$stable_months_1_to_3),
    all(stable_unit_cost[5:7] == unit_costs$stable_months_4_to_6),
    all(stable_unit_cost[8:60] == unit_costs$stable_subsequent_months),
    all(is.finite(cycle_cost)),
    abs(sum(cycle_cost) - tail(result$cumulative_cost, 1)) < 1e-8
  )
  result
}

cost_results <- setNames(
  lapply(names(markov_traces), function(treatment) {
    calculate_cycle_costs(markov_traces[[treatment]], treatment)
  }),
  names(markov_traces)
)
cost_results_by_cycle <- do.call(rbind, cost_results)
rownames(cost_results_by_cycle) <- NULL

total_costs <- data.frame(
  treatment = names(cost_results),
  total_cost = vapply(cost_results, function(x) sum(x$cycle_cost), numeric(1)),
  row.names = NULL
)

# Print all 60 cycles for both treatments, then the totals.
# Keep full precision in the stored results; round only for presentation.
print(cost_results_by_cycle, row.names = FALSE,
      max = nrow(cost_results_by_cycle) * ncol(cost_results_by_cycle))
print(total_costs, row.names = FALSE)

# Step 5: Run after tmz_qalms.R and tmz_costs.R.
# Uses existing totals without redefining input data.
# Comparison: Long-term TMZ therapy minus Standard TMZ therapy.

if (!exists("total_qalms") || !exists("total_costs")) {
  stop("Run tmz_qalms.R and tmz_costs.R before running this script.")
}

get_total <- function(results, treatment, column) {
  value <- results[results$treatment == treatment, column]
  stopifnot(length(value) == 1L, is.finite(value))
  value
}

incremental_cost <-
  get_total(total_costs, "Long-term TMZ therapy", "total_cost") -
  get_total(total_costs, "Standard TMZ therapy", "total_cost")
incremental_qalms <-
  get_total(total_qalms, "Long-term TMZ therapy", "total_qalms") -
  get_total(total_qalms, "Standard TMZ therapy", "total_qalms")
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICER is undefined because incremental health benefit is zero.")
}

# Retain full precision for calculations.
icer_qalm <- incremental_cost / incremental_qalms
icer_qaly <- incremental_cost / incremental_qalys
icer_results <- data.frame(
  outcome = c("Cost per QALM gained", "Cost per QALY gained"),
  incremental_cost = incremental_cost,
  incremental_benefit = c(incremental_qalms, incremental_qalys),
  ICER = c(icer_qalm, icer_qaly)
)

# Display ICERs rounded to whole numbers, with no decimal places.
icer_display <- data.frame(
  outcome = icer_results$outcome,
  ICER = formatC(icer_results$ICER, format = "f", digits = 0, big.mark = ",")
)
cat("Long-term TMZ therapy versus Standard TMZ therapy\n")
print(icer_display, row.names = FALSE, right = FALSE)