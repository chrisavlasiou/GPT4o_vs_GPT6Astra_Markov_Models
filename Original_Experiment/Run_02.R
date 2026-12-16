# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Costs retain the supplied units; currency and price year are unspecified.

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
    states = c("stable", "progressive", "death"),
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Costs retain the supplied units; currency and price year are unspecified.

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
    states = c("stable", "progressive", "death"),
    cycle_length_months = 1,
    time_horizon_months = 60
  )
)

# Step 2: Calculate cohort proportions for exactly 60 numbered cycles.
# Assumptions: all patients initially stable; no recovery from progression;
# death is absorbing. Supplied probabilities apply per monthly transition.
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- as.integer(tmz_inputs$design$time_horizon_months /
                         tmz_inputs$design$cycle_length_months)
stopifnot(n_cycles == 60L)

make_transition_matrix <- function(stable_to_progressive, stable_to_death,
                                   progressive_to_death) {
  states <- c("stable", "progressive", "death")
  # Rows are origin states; columns are destination states.
  transition_matrix <- matrix(
    c(1 - stable_to_progressive - stable_to_death,
      stable_to_progressive, stable_to_death,
      0, 1 - progressive_to_death, progressive_to_death,
      0, 0, 1),
    nrow = 3, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0), all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix, initial_distribution,
                            n_cycles = 60L) {
  stopifnot(n_cycles == 60L,
            identical(names(initial_distribution),
                      rownames(transition_matrix)),
            all(is.finite(initial_distribution)),
            all(initial_distribution >= 0),
            abs(sum(initial_distribution) - 1) < 1e-12)
  occupancy <- matrix(0, nrow = n_cycles, ncol = 3,
                      dimnames = list(NULL, names(initial_distribution)))
  # Cycle 1 is the initial distribution: do not apply a transition here.
  occupancy[1, ] <- initial_distribution
  # Exactly 59 updates; no cycle 0 or cycle 61 is created.
  for (cycle in seq.int(2L, n_cycles)) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% transition_matrix
  }
  stopifnot(nrow(occupancy) == 60L,
            all(abs(rowSums(occupancy) - 1) < 1e-10),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12))
  data.frame(cycle = seq_len(n_cycles), occupancy, row.names = NULL)
}

transition_matrices <- setNames(
  lapply(seq_len(nrow(tmz_inputs$transitions)), function(i) {
    p <- tmz_inputs$transitions[i, ]
    make_transition_matrix(p$stable_to_progressive, p$stable_to_death,
                           p$progressive_to_death)
  }),
  tmz_inputs$transitions$treatment
)

markov_traces <- lapply(transition_matrices, calculate_trace,
                        initial_distribution = initial_distribution,
                        n_cycles = n_cycles)
standard_tmz_trace <- markov_traces[["Standard TMZ therapy"]]
long_term_tmz_trace <- markov_traces[["Long-term TMZ therapy"]]

# Both data frames have columns: cycle, stable, progressive, death.
# Values are cohort proportions. Objects are retained without printing.
# To inspect them interactively, run View(standard_tmz_trace) or
# View(long_term_tmz_trace).

# Step 3: Run after tmz_markov_trace.R in the same R session.
# Reuses existing inputs and traces; no input data are redefined.
# The requested decrement is interpreted as 0.02 utility units per month,
# applied by model cycle, not by each patient's time since progression.
# Death utility is assumed to be zero. No discounting or half-cycle correction.

if (!exists("tmz_inputs") || !exists("standard_tmz_trace") ||
    !exists("long_term_tmz_trace")) {
  stop("Run tmz_markov_trace.R first in this R session.")
}
stopifnot(tmz_inputs$design$cycle_length_months == 1)

calculate_qalms <- function(trace, treatment, inputs) {
  stopifnot(nrow(trace) == 60L,
            all(trace$cycle == seq_len(60L)),
            all(is.finite(as.matrix(trace[c("stable", "progressive", "death")]))),
            all(abs(rowSums(trace[c("stable", "progressive", "death")]) - 1) < 1e-10))
  
  # Cycles 1-2: 0 decrements. Cycles 3-25: 1-23 decrements.
  # Cycles 26-60: retain all 23 decrements (never reset).
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- inputs$utilities$progressive -
    inputs$utilities$decrement_per_consecutive_month_of_progression *
    decrement_count
  
  # Each cycle contributes one month, including cycle 1 as requested.
  stable_qalms <- trace$stable * inputs$utilities$stable *
    inputs$design$cycle_length_months
  progressive_qalms <- trace$progressive * progressive_utility *
    inputs$design$cycle_length_months
  death_qalms <- trace$death * 0
  cycle_qalms <- stable_qalms + progressive_qalms + death_qalms
  
  stopifnot(all(decrement_count[1:2] == 0L),
            all(decrement_count[3:25] == seq_len(23L)),
            all(decrement_count[26:60] == 23L),
            all(progressive_utility[26:60] == progressive_utility[25]))
  
  data.frame(
    treatment = treatment,
    trace,
    stable_utility = inputs$utilities$stable,
    decrement_count = decrement_count,
    progressive_utility = progressive_utility,
    death_utility = 0,
    stable_qalms = stable_qalms,
    progressive_qalms = progressive_qalms,
    death_qalms = death_qalms,
    cycle_qalms = cycle_qalms,
    cumulative_qalms = cumsum(cycle_qalms),
    row.names = NULL
  )
}

standard_tmz_qalms <- calculate_qalms(
  standard_tmz_trace, tmz_inputs$transitions$treatment[1], tmz_inputs)
long_term_tmz_qalms <- calculate_qalms(
  long_term_tmz_trace, tmz_inputs$transitions$treatment[2], tmz_inputs)

qalms_by_cycle <- rbind(standard_tmz_qalms, long_term_tmz_qalms)
total_qalms <- data.frame(
  treatment = tmz_inputs$transitions$treatment,
  total_qalms = c(sum(standard_tmz_qalms$cycle_qalms),
                  sum(long_term_tmz_qalms$cycle_qalms))
)

# Print every cycle for both treatments, followed by totals per patient.
print(qalms_by_cycle, row.names = FALSE, max = nrow(qalms_by_cycle) *
        ncol(qalms_by_cycle))
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)
print(total_qalys, row.names = FALSE)

# Step 4: Run after tmz_markov_trace.R in the same R session.
# Reuses existing inputs and traces; no input data are redefined.
# Costs are per patient, in the originally supplied currency units.
# No discounting or half-cycle correction is applied.
# Cycle 1 is the initial distribution and is costed as explicitly requested.

if (!exists("tmz_inputs") || !exists("standard_tmz_trace") ||
    !exists("long_term_tmz_trace")) {
  stop("Run tmz_markov_trace.R first in this R session.")
}
stopifnot(tmz_inputs$design$cycle_length_months == 1)

calculate_costs <- function(trace, treatment, inputs) {
  stopifnot(nrow(trace) == 60L,
            all(trace$cycle == seq_len(60L)))
  occupancy <- as.matrix(trace[c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= 0),
            all(abs(rowSums(occupancy) - 1) < 1e-10))
  cost_inputs <- inputs$costs[inputs$costs$treatment == treatment, , drop = FALSE]
  stopifnot(nrow(cost_inputs) == 1L)
  
  # Cycle 2 = month 1, ..., cycle 60 = month 59.
  # The initial cycle receives the same unit costs as months 1-3.
  stable_unit_cost <- ifelse(
    trace$cycle <= 4L, cost_inputs$stable_months_1_to_3,
    ifelse(trace$cycle <= 7L, cost_inputs$stable_months_4_to_6,
           cost_inputs$stable_subsequent_months)
  )
  stopifnot(sum(trace$cycle <= 4L) == 4L,
            sum(trace$cycle >= 5L & trace$cycle <= 7L) == 3L,
            sum(trace$cycle >= 8L) == 53L)
  
  stable_cost <- trace$stable * stable_unit_cost
  progressive_cost <- trace$progressive * cost_inputs$progressive
  death_cost <- trace$death * cost_inputs$death
  cycle_cost <- stable_cost + progressive_cost + death_cost
  
  data.frame(
    treatment = treatment,
    cycle = trace$cycle,
    month = trace$cycle - 1L,  # Month 0 labels the costed initial distribution.
    stable = trace$stable,
    progressive = trace$progressive,
    death = trace$death,
    stable_unit_cost = stable_unit_cost,
    progressive_unit_cost = cost_inputs$progressive,
    death_unit_cost = cost_inputs$death,
    stable_cost = stable_cost,
    progressive_cost = progressive_cost,
    death_cost = death_cost,
    cycle_cost = cycle_cost,
    cumulative_cost = cumsum(cycle_cost),
    row.names = NULL
  )
}

standard_tmz_costs <- calculate_costs(
  standard_tmz_trace, tmz_inputs$transitions$treatment[1], tmz_inputs)
long_term_tmz_costs <- calculate_costs(
  long_term_tmz_trace, tmz_inputs$transitions$treatment[2], tmz_inputs)

costs_by_cycle <- rbind(standard_tmz_costs, long_term_tmz_costs)
total_costs <- data.frame(
  treatment = tmz_inputs$transitions$treatment,
  total_cost = c(sum(standard_tmz_costs$cycle_cost),
                 sum(long_term_tmz_costs$cycle_cost))
)

# Keep full precision in the stored results; print all 60 cycles per treatment.
print(costs_by_cycle, row.names = FALSE,
      max = nrow(costs_by_cycle) * ncol(costs_by_cycle))
print(total_costs, row.names = FALSE)

# Step 5: Run after tmz_markov_trace.R, tmz_qalms.R, and tmz_costs.R.
# Reuses existing totals; does not redefine input data.
# Comparator: Standard TMZ therapy. Intervention: Long-term TMZ therapy.

if (!exists("tmz_inputs") || !exists("total_costs") ||
    !exists("total_qalms")) {
  stop("Run the trace, QALM, and cost scripts first in this R session.")
}

comparator <- tmz_inputs$transitions$treatment[1]
intervention <- tmz_inputs$transitions$treatment[2]

get_total <- function(results, treatment, column) {
  value <- results[results$treatment == treatment, column]
  stopifnot(length(value) == 1L, is.finite(value))
  value
}

incremental_cost <- get_total(total_costs, intervention, "total_cost") -
  get_total(total_costs, comparator, "total_cost")
incremental_qalms <- get_total(total_qalms, intervention, "total_qalms") -
  get_total(total_qalms, comparator, "total_qalms")
incremental_qalys <- incremental_qalms / 12

if (incremental_qalms == 0) {
  stop("ICER is undefined because incremental health benefit is zero.")
}

# Retain full precision for all calculations.
icer_results <- data.frame(
  comparison = paste(intervention, "versus", comparator),
  outcome = c("QALM", "QALY"),
  incremental_cost = incremental_cost,
  incremental_effect = c(incremental_qalms, incremental_qalys),
  icer = incremental_cost / c(incremental_qalms, incremental_qalys)
)

# Format only the display: round to whole currency units without decimals.
icer_display <- data.frame(
  comparison = icer_results$comparison,
  measure = paste("Cost per additional", icer_results$outcome),
  ICER = formatC(icer_results$icer, format = "f", digits = 0, big.mark = ",")
)
print(icer_display, row.names = FALSE)