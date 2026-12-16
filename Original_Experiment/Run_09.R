# Store model inputs without printing
inputs <- list(
  transitions = list(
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
    cycle_length_months = 1L,
    time_horizon_months = 60L
  )
)

# Three-state cohort Markov traces; base R only.
# Exactly 60 rows: cycle 1 is baseline; cycles 2:60 apply 59 transitions.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing. Supplied probabilities are monthly probabilities.

states <- c("stable", "progressive", "death")
n_cycles <- 60L
cycle_length_months <- 1L
initial_distribution <- c(stable = 1, progressive = 0, death = 0)

transition_inputs <- list(
  standard_tmz = c(stable_to_progressive = 0.0956,
                   stable_to_death = 0.0464,
                   progressive_to_death = 0.0861),
  long_term_tmz = c(stable_to_progressive = 0.0894,
                    stable_to_death = 0.0397,
                    progressive_to_death = 0.0689)
)

make_transition_matrix <- function(p) {
  # Rows are origin states; columns are destination states.
  P <- matrix(c(
    1 - p["stable_to_progressive"] - p["stable_to_death"],
    p["stable_to_progressive"], p["stable_to_death"],
    0, 1 - p["progressive_to_death"], p["progressive_to_death"],
    0, 0, 1
  ), nrow = 3L, byrow = TRUE, dimnames = list(states, states))
  stopifnot(all(is.finite(P)), all(P >= 0), all(P <= 1),
            all(abs(rowSums(P) - 1) < 1e-12))
  P
}

calculate_trace <- function(P, initial, n_cycles) {
  stopifnot(n_cycles >= 1L, n_cycles == as.integer(n_cycles),
            identical(names(initial), colnames(P)),
            all(is.finite(initial)), all(initial >= 0),
            abs(sum(initial) - 1) < 1e-12)
  trace <- matrix(0, nrow = n_cycles, ncol = length(initial),
                  dimnames = list(NULL, names(initial)))
  trace[1L, ] <- initial  # No transition at cycle 1.
  if (n_cycles > 1L) {
    for (cycle in seq.int(2L, n_cycles)) {
      trace[cycle, ] <- trace[cycle - 1L, ] %*% P
    }
  }
  stopifnot(nrow(trace) == n_cycles,
            all(abs(rowSums(trace) - 1) < 1e-10),
            all(trace >= -1e-12), all(trace <= 1 + 1e-12),
            all(diff(trace[, "death"]) >= -1e-12),
            all(trace[1L, ] == initial))
  data.frame(cycle = seq_len(n_cycles), trace, row.names = NULL)
}

transition_matrices <- lapply(transition_inputs, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial = initial_distribution, n_cycles = n_cycles)
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Independent first-transition checks guard against baseline/off-by-one errors.
stopifnot(
  identical(trace_standard_tmz$cycle, 1:60),
  identical(trace_long_term_tmz$cycle, 1:60),
  max(abs(as.numeric(trace_standard_tmz[2L, states]) -
            c(0.8580, 0.0956, 0.0464))) < 1e-12,
  max(abs(as.numeric(trace_long_term_tmz[2L, states]) -
            c(0.8709, 0.0894, 0.0397))) < 1e-12
)

# Results remain stored without automatic printing.
# To inspect: print(trace_standard_tmz); print(trace_long_term_tmz)
# Cycle 60 is 59 months after baseline under the requested indexing.
# Costs and utilities do not affect these state-occupancy calculations.

# Run after the existing input-data and Markov-trace scripts.
# Uses inputs, trace_standard_tmz and trace_long_term_tmz; no data redefined.
# Implements the requested MODEL-CYCLE schedule, not time since progression
# for each entering cohort. All progressive patients in a cycle receive
# the same utility, including patients newly entering progression.
# The supplied 0.02 decrement is interpreted as a utility-weight reduction
# per specified month. Utility multiplied by months gives QALMs;
# divide total QALMs by 12 to express the result as QALYs.

stopifnot(
  exists("inputs"), exists("trace_standard_tmz"),
  exists("trace_long_term_tmz"),
  inputs$design$cycle_length_months == 1,
  inputs$design$time_horizon_months == 60,
  is.finite(inputs$utilities$stable),
  is.finite(inputs$utilities$progressive),
  is.finite(inputs$utilities$decrement_per_consecutive_month_of_progression)
)

calculate_qalms <- function(trace, inputs) {
  stopifnot(
    nrow(trace) == 60L,
    identical(as.integer(trace$cycle), seq_len(60L)),
    all(c("stable", "progressive", "death") %in% names(trace))
  )
  occupancy <- as.matrix(trace[, c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  
  # Cycles 1-2: zero decrements. Cycles 3-25: 1 through 23 decrements.
  # Cycles 26-60: retain all 23 decrements; no reset or further decrease.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    inputs$utilities$decrement_per_consecutive_month_of_progression *
    decrement_count
  
  stable_qalms <- trace$stable * inputs$utilities$stable *
    inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    inputs$design$cycle_length_months
  death_qalms <- trace$death * 0  # Death utility is zero.
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  results <- data.frame(
    cycle = trace$cycle,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    progressive_decrements = decrement_count,
    progressive_utility = progressive_utility,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = cycle_qalms,
    cumulative_qalms = cumsum(cycle_qalms)
  )
  
  stopifnot(
    all(decrement_count[1:2] == 0L),
    all(decrement_count[3:25] == seq_len(23L)),
    all(decrement_count[25:60] == 23L),
    all(progressive_utility[25:60] == progressive_utility[25L]),
    abs(sum(cycle_qalms) - tail(results$cumulative_qalms, 1L)) < 1e-10
  )
  results
}

qalms_standard_tmz <- calculate_qalms(trace_standard_tmz, inputs)
qalms_long_term_tmz <- calculate_qalms(trace_long_term_tmz, inputs)

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Print all 60 cycles for each treatment, then the totals.
print(qalms_standard_tmz, row.names = FALSE, max = 10000)
print(qalms_long_term_tmz, row.names = FALSE, max = 10000)
print(total_qalms, row.names = FALSE)

# Per request, each of the 60 rows, including baseline cycle 1, contributes
# one month of utility. No discounting or half-cycle correction is applied.

total_qalms$total_qalys <- total_qalms$total_qalms / 12
print(total_qalms, row.names = FALSE)

# Run after the existing input-data and Markov-trace scripts.
# Reuses inputs, trace_standard_tmz and trace_long_term_tmz.
# Cycle 1 is baseline; cycle 2 is month 1, ..., cycle 60 is month 59.
# As requested, baseline incurs a full cycle of costs using month 1-3 rates.
# No discounting or half-cycle correction is applied.

stopifnot(exists("inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_costs <- function(trace, cost_inputs) {
  states <- c("stable", "progressive", "death")
  required_costs <- c("stable_months_1_to_3", "stable_months_4_to_6",
                      "stable_subsequent_months", "progressive", "death")
  stopifnot(nrow(trace) == 60L,
            identical(as.integer(trace$cycle), seq_len(60L)),
            all(states %in% names(trace)),
            all(required_costs %in% names(cost_inputs)),
            all(is.finite(cost_inputs[required_costs])))
  occupancy <- as.matrix(trace[, states])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= -1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  
  # Exactly 4 cycles, 3 cycles and 53 cycles in the respective cost bands.
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, cost_inputs["stable_months_1_to_3"],
    ifelse(trace$cycle <= 7L, cost_inputs["stable_months_4_to_6"],
           cost_inputs["stable_subsequent_months"])
  )
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * cost_inputs["progressive"]
  death_cost <- trace$death * cost_inputs["death"]
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  results <- data.frame(
    cycle = trace$cycle,
    month = trace$cycle - 1L,
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = unname(cost_inputs["progressive"]),
    death_unit_cost = unname(cost_inputs["death"]),
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost)
  )
  stopifnot(
    sum(trace$cycle <= 4L) == 4L,
    sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
    sum(trace$cycle >= 8L) == 53L,
    all(stable_unit_cost[1:4] == cost_inputs["stable_months_1_to_3"]),
    all(stable_unit_cost[5:7] == cost_inputs["stable_months_4_to_6"]),
    all(stable_unit_cost[8:60] == cost_inputs["stable_subsequent_months"]),
    abs(sum(cycle_cost) - tail(results$cumulative_cost, 1L)) < 1e-8
  )
  results
}

costs_standard_tmz <- calculate_costs(
  trace_standard_tmz, inputs$costs$standard_tmz
)
costs_long_term_tmz <- calculate_costs(
  trace_long_term_tmz, inputs$costs$long_term_tmz
)

total_costs <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Keep full precision in the stored results; round only for display.
print_cost_results <- function(results) {
  display <- results
  cost_columns <- c("stable_unit_cost", "progressive_unit_cost",
                    "death_unit_cost", "stable_cost", "progressive_cost",
                    "death_cost", "cycle_cost", "cumulative_cost")
  display[cost_columns] <- lapply(display[cost_columns], round, digits = 2L)
  print(display, row.names = FALSE, max = 10000)
}
cat("\nStandard TMZ therapy: costs per cycle\n")
print_cost_results(costs_standard_tmz)
cat("\nLong-term TMZ therapy: costs per cycle\n")
print_cost_results(costs_long_term_tmz)
cat("\nTotal costs per patient across all 60 cycles\n")
total_costs_display <- total_costs
total_costs_display$total_cost <- round(total_costs_display$total_cost, 2L)
print(total_costs_display, row.names = FALSE)

# Run after the existing QALM and cost scripts.
# Comparison: Long-term TMZ therapy versus Standard TMZ therapy.
# Reuses full-precision total_costs and total_qalms; no inputs redefined.

stopifnot(exists("total_costs"), exists("total_qalms"))
get_total <- function(results, treatment_name, value_column) {
  row <- which(results$treatment == treatment_name)
  stopifnot(length(row) == 1L, value_column %in% names(results))
  value <- results[[value_column]][row]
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
  stop("ICERs are undefined because incremental effectiveness is zero.")
}

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Retain full precision for subsequent calculations.
icer_results <- data.frame(
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_effect = c(incremental_qalms, incremental_qalys),
  icer = c(icer_per_qalm, icer_per_qaly)
)
stopifnot(isTRUE(all.equal(icer_per_qaly, 12 * icer_per_qalm)))

# Format only the displayed ICERs: whole numbers, no decimal places.
icer_display <- data.frame(
  comparison = "Long-term TMZ versus Standard TMZ",
  measure = c("Cost per additional QALM", "Cost per additional QALY"),
  ICER = formatC(icer_results$icer, format = "f", digits = 0, big.mark = ",")
)
print(icer_display, row.names = FALSE)
