# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Transition probabilities are stored for the supplied monthly cycle.
# Costs retain the supplied units; no currency was specified.
tmz_inputs <- list(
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
  design = list(cycle_length_months = 1, time_horizon_months = 60)
)

# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Transition probabilities are stored for the supplied monthly cycle.
# Costs retain the supplied units; no currency was specified.
tmz_inputs <- list(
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
  design = list(cycle_length_months = 1, time_horizon_months = 60)
)

# Step 2: Calculate state occupancy (proportions), with no extra cycles.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing; supplied transition probabilities remain constant.
# Cycle 1 is baseline (elapsed time zero), so 60 rows involve 59 transitions.
states <- c("stable", "progressive", "death")
n_cycles <- 60L
initial_distribution <- c(stable = 1, progressive = 0, death = 0)

make_transition_matrix <- function(p) {
  P <- matrix(c(
    1 - p["stable_to_progressive"] - p["stable_to_death"],
    p["stable_to_progressive"], p["stable_to_death"],
    0, 1 - p["progressive_to_death"], p["progressive_to_death"],
    0, 0, 1
  ), nrow = 3L, byrow = TRUE,
  dimnames = list(from = states, to = states))
  stopifnot(all(is.finite(P)), all(P >= 0), all(P <= 1),
            all(abs(rowSums(P) - 1) < 1e-12))
  P
}

calculate_trace <- function(P, initial = initial_distribution) {
  stopifnot(identical(names(initial), states),
            all(is.finite(initial)), all(initial >= 0),
            abs(sum(initial) - 1) < 1e-12)
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(states),
                      dimnames = list(NULL, states))
  occupancy[1L, ] <- initial  # No transition at cycle 1.
  for (cycle in 2L:n_cycles) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% P
  }
  trace <- data.frame(cycle = seq_len(n_cycles), occupancy,
                      row.names = NULL)
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, 1L:60L),
            all(occupancy[1L, ] == initial),
            all(abs(rowSums(occupancy) - 1) < 1e-12),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12))
  trace
}

transition_matrices <- lapply(tmz_inputs$transitions, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace)
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Traces are stored silently. To display or export, run these lines as needed:
# print(trace_standard_tmz, row.names = FALSE)
# print(trace_long_term_tmz, row.names = FALSE)
# write.csv(trace_standard_tmz, "trace_standard_tmz.csv", row.names = FALSE)
# write.csv(trace_long_term_tmz, "trace_long_term_tmz.csv", row.names = FALSE)

# Step 3: Run after tmz_markov_trace.R in the same R session.
# Reuses tmz_inputs, trace_standard_tmz and trace_long_term_tmz;
# does not redefine or reload the input data.
required_objects <- c("tmz_inputs", "trace_standard_tmz", "trace_long_term_tmz")
if (!all(vapply(required_objects, exists, logical(1), inherits = TRUE))) {
  stop("Run tmz_markov_trace.R first to create the inputs and both traces.")
}

calculate_qalms <- function(trace, treatment) {
  states <- c("stable", "progressive", "death")
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), 1L:60L),
            all(states %in% names(trace)),
            all(is.finite(as.matrix(trace[states]))),
            all(as.matrix(trace[states]) >= -1e-12),
            all(abs(rowSums(trace[states]) - 1) < 1e-12),
            tmz_inputs$design$cycle_length_months == 1)
  
  # Calendar-cycle schedule requested: 0 decrements in cycles 1 and 2,
  # 1 in cycle 3, ..., 23 in cycle 25; capped at 23 thereafter.
  # This is not a time-since-progression cohort calculation: all progressive
  # patients in a given cycle receive the same utility, including new entrants.
  # Interpret the supplied 0.02 as a decrement in utility per specified month,
  # not as an absolute 0.02 QALY loss (which would equal 0.24 QALMs).
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- tmz_inputs$utilities$progressive -
    decrement_count *
    tmz_inputs$utilities$decrement_per_consecutive_month_of_progression
  
  # QALMs = occupancy * utility * cycle length in months.
  # Death utility is assumed zero. No discounting or half-cycle correction.
  stable_qalms <- trace$stable * tmz_inputs$utilities$stable *
    tmz_inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    tmz_inputs$design$cycle_length_months
  death_qalms <- trace$death * 0
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  stopifnot(decrement_count[3L] == 1L,
            decrement_count[25L] == 23L,
            all(decrement_count[26L:60L] == 23L),
            all(progressive_utility[26L:60L] == progressive_utility[25L]))
  
  data.frame(
    treatment = treatment,
    cycle = trace$cycle,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    progressive_decrements = decrement_count,
    stable_utility = tmz_inputs$utilities$stable,
    progressive_utility = progressive_utility,
    death_utility = 0,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = cycle_qalms,
    cumulative_qalms = cumsum(cycle_qalms)
  )
}

qalms_standard_tmz <- calculate_qalms(trace_standard_tmz, "Standard TMZ")
qalms_long_term_tmz <- calculate_qalms(trace_long_term_tmz, "Long-term TMZ")
qalms_by_cycle <- rbind(qalms_standard_tmz, qalms_long_term_tmz)
rownames(qalms_by_cycle) <- NULL

total_qalms <- data.frame(
  treatment = c("Standard TMZ", "Long-term TMZ"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Display every cycle for each treatment, followed by totals.
print(qalms_standard_tmz, row.names = FALSE, max = 10000)
print(qalms_long_term_tmz, row.names = FALSE, max = 10000)
print(total_qalms, row.names = FALSE)

# Optional export:
# write.csv(qalms_by_cycle, "tmz_qalms_by_cycle.csv", row.names = FALSE)
# write.csv(total_qalms, "tmz_total_qalms.csv", row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)
print(total_qalys, row.names = FALSE)

# Step 4: Cycle-specific costs and total costs for both treatments.
# Run after tmz_markov_trace.R in the same R session.
# Reuses the existing inputs and traces; no input data are redefined.
required_objects <- c("tmz_inputs", "trace_standard_tmz", "trace_long_term_tmz")
if (!all(vapply(required_objects, exists, logical(1), inherits = TRUE))) {
  stop("Run tmz_markov_trace.R first to create the inputs and both traces.")
}

calculate_costs <- function(trace, unit_costs, treatment) {
  states <- c("stable", "progressive", "death")
  required_costs <- c("stable_months_1_to_3", "stable_months_4_to_6",
                      "stable_subsequent_months", "progressive", "death")
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), 1L:60L),
            all(states %in% names(trace)),
            all(required_costs %in% names(unit_costs)),
            all(is.finite(unit_costs[required_costs])),
            all(unit_costs[required_costs] >= 0),
            tmz_inputs$design$cycle_length_months == 1)
  occupancy <- as.matrix(trace[states])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-12))
  
  # Cycle 1 is baseline; cycle 2 is month 1, ..., cycle 60 is month 59.
  # Baseline is charged a full cycle using the months 1-3 stable cost.
  # Stable cost bands: cycles 1-4 (4), 5-7 (3), and 8-60 (53).
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, unit_costs["stable_months_1_to_3"],
    ifelse(trace$cycle <= 7L, unit_costs["stable_months_4_to_6"],
           unit_costs["stable_subsequent_months"])
  )
  stopifnot(sum(trace$cycle <= 4L) == 4L,
            sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
            sum(trace$cycle >= 8L) == 53L)
  
  # Expected per-patient cost = state occupancy * state cost per cycle.
  # Sum all 60 cycles, including baseline, as requested.
  # No discounting or half-cycle correction is applied.
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * unname(unit_costs["progressive"])
  death_cost <- trace$death * unname(unit_costs["death"])
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  data.frame(
    treatment = treatment,
    cycle = trace$cycle,
    month = trace$cycle - 1L,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = unname(unit_costs["progressive"]),
    death_unit_cost = unname(unit_costs["death"]),
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost)
  )
}

costs_standard_tmz <- calculate_costs(
  trace_standard_tmz, tmz_inputs$costs$standard_tmz, "Standard TMZ")
costs_long_term_tmz <- calculate_costs(
  trace_long_term_tmz, tmz_inputs$costs$long_term_tmz, "Long-term TMZ")
costs_by_cycle <- rbind(costs_standard_tmz, costs_long_term_tmz)
rownames(costs_by_cycle) <- NULL

total_costs <- data.frame(
  treatment = c("Standard TMZ", "Long-term TMZ"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Display all 60 cycles for each treatment and the total costs.
print(costs_standard_tmz, row.names = FALSE, max = 10000)
print(costs_long_term_tmz, row.names = FALSE, max = 10000)
print(total_costs, row.names = FALSE)

# Optional exports (retain full precision until reporting):
# write.csv(costs_by_cycle, "tmz_costs_by_cycle.csv", row.names = FALSE)
# write.csv(total_costs, "tmz_total_costs.csv", row.names = FALSE)

# Step 5: ICERs for Long-term TMZ versus Standard TMZ.
# Run after tmz_qalms.R and tmz_costs.R in the same R session.
# Reuses full-precision totals; does not redefine input data.
if (!exists("total_qalms") || !exists("total_costs")) {
  stop("Run tmz_qalms.R and tmz_costs.R first.")
}

get_total <- function(results, treatment_name, value_column) {
  stopifnot(all(c("treatment", value_column) %in% names(results)))
  index <- which(results$treatment == treatment_name)
  if (length(index) != 1L) stop("Expected exactly one row per treatment.")
  value <- results[[value_column]][index]
  stopifnot(is.numeric(value), is.finite(value))
  value
}

incremental_cost <-
  get_total(total_costs, "Long-term TMZ", "total_cost") -
  get_total(total_costs, "Standard TMZ", "total_cost")
incremental_qalms <-
  get_total(total_qalms, "Long-term TMZ", "total_qalms") -
  get_total(total_qalms, "Standard TMZ", "total_qalms")
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICER is undefined: incremental health benefit is zero.")
}

# Preserve full precision in the numeric results.
icer_results <- data.frame(
  comparison = "Long-term TMZ versus Standard TMZ",
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_effect = c(incremental_qalms, incremental_qalys),
  ICER = incremental_cost / c(incremental_qalms, incremental_qalys)
)

# Round only for display; show no decimals or scientific notation.
icer_display <- data.frame(
  comparison = icer_results$comparison,
  measure = c("Cost per additional QALM", "Cost per additional QALY"),
  ICER = formatC(icer_results$ICER, format = "f", digits = 0, big.mark = ",")
)
print(icer_display, row.names = FALSE, right = FALSE)