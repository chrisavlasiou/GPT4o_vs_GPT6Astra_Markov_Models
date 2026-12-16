# Step 1: Store supplied inputs only. Sourcing this file produces no output.
tmz_inputs <- list(
  transition_probabilities = data.frame(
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
tmz_inputs <- list(
  transition_probabilities = data.frame(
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

# Step 2: Cohort Markov traces.
# Assumptions: all patients initially stable; no return from progression;
# death is absorbing. Rows of each matrix are origins, columns destinations.
# Exactly 60 recorded cycles: cycle 1 is baseline (elapsed month 0),
# and cycle 60 follows 59 monthly transitions (elapsed month 59).
states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L

make_transition_matrix <- function(p) {
  transition_matrix <- matrix(c(
    1 - p$stable_to_progressive - p$stable_to_death,
    p$stable_to_progressive, p$stable_to_death,
    0, 1 - p$progressive_to_death, p$progressive_to_death,
    0, 0, 1
  ), nrow = 3L, byrow = TRUE, dimnames = list(states, states))
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0), all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix, initial_distribution, n_cycles) {
  stopifnot(n_cycles == 60L,
            identical(names(initial_distribution), states),
            all(is.finite(initial_distribution)),
            all(initial_distribution >= 0),
            abs(sum(initial_distribution) - 1) < 1e-12)
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(states),
                      dimnames = list(NULL, states))
  occupancy[1L, ] <- initial_distribution
  for (cycle in seq.int(2L, n_cycles)) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% transition_matrix
  }
  trace <- data.frame(cycle = seq_len(n_cycles), occupancy,
                      row.names = NULL, check.names = FALSE)
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, seq_len(60L)),
            all(abs(occupancy[1L, ] - initial_distribution) < 1e-12),
            all(abs(rowSums(occupancy) - 1) < 1e-12),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12))
  trace
}

probabilities <- tmz_inputs$transition_probabilities
transition_matrices <- setNames(lapply(seq_len(nrow(probabilities)), function(i) {
  make_transition_matrix(probabilities[i, , drop = FALSE])
}), probabilities$treatment)

markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial_distribution = initial_distribution,
                        n_cycles = n_cycles)
trace_standard_tmz <- markov_traces[["Standard TMZ therapy"]]
trace_long_term_tmz <- markov_traces[["Long-term TMZ therapy"]]

# Verify cycle 2 applies exactly one transition to the all-stable baseline.
stopifnot(
  isTRUE(all.equal(unname(as.numeric(trace_standard_tmz[2L, states])),
                   c(0.8580, 0.0956, 0.0464), tolerance = 1e-12)),
  isTRUE(all.equal(unname(as.numeric(trace_long_term_tmz[2L, states])),
                   c(0.8709, 0.0894, 0.0397), tolerance = 1e-12))
)
# Results remain stored without printing. To inspect, run:
# View(trace_standard_tmz)
# View(trace_long_term_tmz)

# Step 3: Calculate QALMs using existing inputs and Markov traces.
# Run tmz_markov_trace.R first in the same R session.
# No input data or traces are redefined here.
# The requested decrement follows model cycle, not individual time in progression.
# Interpret the decrement as 0.02 utility units per monthly step; death utility is 0.
if (!exists("tmz_inputs") || !exists("markov_traces")) {
  stop("Run tmz_markov_trace.R first to create tmz_inputs and markov_traces.")
}

calculate_qalms <- function(trace, inputs) {
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, seq_len(60L)),
            inputs$design$cycle_length_months == 1,
            all(c("stable", "progressive", "death") %in% names(trace)))
  
  # Zero decrements in cycles 1-2, 1-23 decrements in cycles 3-25,
  # and exactly 23 decrements in every cycle thereafter.
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    decrement_count * inputs$utilities$decrement_per_consecutive_month_of_progression
  
  result <- trace
  result$progressive_decrement_count <- decrement_count
  result$utility_stable <- inputs$utilities$stable
  result$utility_progressive <- progressive_utility
  result$utility_death <- 0
  result$qalm_stable <- result$stable * result$utility_stable *
    inputs$design$cycle_length_months
  result$qalm_progressive <- result$progressive * result$utility_progressive *
    inputs$design$cycle_length_months
  result$qalm_death <- result$death * result$utility_death *
    inputs$design$cycle_length_months
  result$qalm_cycle <- result$qalm_stable + result$qalm_progressive + result$qalm_death
  result$qalm_cumulative <- cumsum(result$qalm_cycle)
  
  stopifnot(identical(as.integer(decrement_count[c(1, 2, 3, 25, 26, 60)]),
                      c(0L, 0L, 1L, 23L, 23L, 23L)),
            all(progressive_utility[26:60] == progressive_utility[25]),
            all(is.finite(result$qalm_cycle)))
  result
}

qalm_results <- lapply(markov_traces, calculate_qalms, inputs = tmz_inputs)
qalms_standard_tmz <- qalm_results[["Standard TMZ therapy"]]
qalms_long_term_tmz <- qalm_results[["Long-term TMZ therapy"]]

total_qalms <- data.frame(
  treatment = names(qalm_results),
  total_qalms = vapply(qalm_results, function(x) sum(x$qalm_cycle), numeric(1)),
  row.names = NULL
)

# All 60 rows per treatment are included, including the initial cycle.
# Undiscounted QALMs, with no half-cycle correction or conversion to QALYs.
for (treatment in names(qalm_results)) {
  cat("\n", treatment, "\n", sep = "")
  print(qalm_results[[treatment]], row.names = FALSE, max = 10000)
}
cat("\nTotal QALMs across cycles 1-60\n")
print(total_qalms, row.names = FALSE)

total_qalms$total_qalys <- total_qalms$total_qalms / 12
print(total_qalms, row.names = FALSE)

# Step 4: Cycle costs using the existing inputs and Markov traces.
# Run tmz_markov_trace.R first in the same R session.
# Input data and Markov traces are not redefined.
if (!exists("tmz_inputs") || !exists("markov_traces")) {
  stop("Run tmz_markov_trace.R first to create tmz_inputs and markov_traces.")
}

calculate_cycle_costs <- function(trace, treatment, inputs) {
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, seq_len(60L)),
            inputs$design$cycle_length_months == 1,
            all(c("stable", "progressive", "death") %in% names(trace)))
  unit_costs <- inputs$costs[inputs$costs$treatment == treatment, , drop = FALSE]
  stopifnot(nrow(unit_costs) == 1L)
  
  result <- trace
  result$month <- result$cycle - 1L
  # Cycle 1 is baseline but incurs the same unit costs as cycles 2-4.
  result$stable_unit_cost <- ifelse(
    result$cycle <= 4L, unit_costs$stable_months_1_to_3,
    ifelse(result$cycle <= 7L, unit_costs$stable_months_4_to_6,
           unit_costs$stable_subsequent_months)
  )
  result$progressive_unit_cost <- unit_costs$progressive
  result$death_unit_cost <- unit_costs$death
  result$cost_stable <- result$stable * result$stable_unit_cost
  result$cost_progressive <- result$progressive * result$progressive_unit_cost
  result$cost_death <- result$death * result$death_unit_cost
  result$cost_cycle <- result$cost_stable + result$cost_progressive + result$cost_death
  result$cost_cumulative <- cumsum(result$cost_cycle)
  
  stopifnot(sum(result$cycle <= 4L) == 4L,
            sum(result$cycle >= 5L & result$cycle <= 7L) == 3L,
            sum(result$cycle >= 8L) == 53L,
            all(result$stable_unit_cost[1:4] == unit_costs$stable_months_1_to_3),
            all(result$stable_unit_cost[5:7] == unit_costs$stable_months_4_to_6),
            all(result$stable_unit_cost[8:60] == unit_costs$stable_subsequent_months),
            all(is.finite(result$cost_cycle)))
  result
}

cost_results <- setNames(lapply(names(markov_traces), function(treatment) {
  calculate_cycle_costs(markov_traces[[treatment]], treatment, tmz_inputs)
}), names(markov_traces))
costs_standard_tmz <- cost_results[["Standard TMZ therapy"]]
costs_long_term_tmz <- cost_results[["Long-term TMZ therapy"]]

total_costs <- data.frame(
  treatment = names(cost_results),
  total_cost = vapply(cost_results, function(x) sum(x$cost_cycle), numeric(1)),
  row.names = NULL
)

# Expected costs per initial patient, in the supplied cost units.
# All 60 cycles are included; no discounting or half-cycle correction.
# Calculations retain full precision; rounding below is for display only.
for (treatment in names(cost_results)) {
  cat("\n", treatment, "\n", sep = "")
  print(cost_results[[treatment]], row.names = FALSE, max = 10000)
}
cat("\nTotal costs across cycles 1-60\n")
total_costs_display <- total_costs
total_costs_display$total_cost <- round(total_costs_display$total_cost, 2)
print(total_costs_display, row.names = FALSE)

# Step 5: ICERs for Long-term TMZ therapy versus Standard TMZ therapy.
# Run tmz_markov_trace.R, tmz_qalms.R and tmz_costs.R first.
# Reuse full-precision totals; do not redefine input data.
if (!exists("total_costs") || !exists("total_qalms")) {
  stop("Run the trace, QALM and cost scripts first in the same R session.")
}

standard <- "Standard TMZ therapy"
long_term <- "Long-term TMZ therapy"
get_total <- function(table, treatment, column) {
  value <- table[table$treatment == treatment, column]
  stopifnot(length(value) == 1L, is.finite(value))
  value
}

incremental_cost <- get_total(total_costs, long_term, "total_cost") -
  get_total(total_costs, standard, "total_cost")
incremental_qalms <- get_total(total_qalms, long_term, "total_qalms") -
  get_total(total_qalms, standard, "total_qalms")
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICERs are undefined because incremental effectiveness is zero.")
}

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Preserve numeric ICERs at full precision; round only for display.
icer_results <- data.frame(
  outcome = c("Cost per QALM gained", "Cost per QALY gained"),
  icer = c(icer_per_qalm, icer_per_qaly)
)
icer_display <- icer_results
icer_display$icer <- formatC(icer_results$icer, format = "f", digits = 0,
                             big.mark = ",")
cat("Long-term TMZ therapy versus Standard TMZ therapy\n")
print(icer_display, row.names = FALSE, right = FALSE)